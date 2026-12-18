"""Reading an AnnData object the way Seurat reads its own object.

Seurat keeps log-normalised values in the ``data`` layer, scaled values in
``scale.data``, reductions under short names and an active identity. AnnData
has ``X``, ``raw``, ``layers``, ``obsm`` and ``obs``. The helpers here map one
onto the other.
"""

from __future__ import annotations

import re
import warnings
from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy import sparse

from ._profile import Profile

_IDENT_CANDIDATES = ("seurat_clusters", "leiden", "louvain")
_DEFAULT_REDUCTIONS = ("umap", "tsne", "pca")


def reduction_name(key: str) -> str:
    """Strip AnnData's ``X_`` prefix from an ``obsm`` key."""
    return key[2:] if key.startswith("X_") else key


def find_reduction(adata, reduction: str | None) -> str:
    """Return the ``obsm`` key for a reduction.

    Without a name the search follows Seurat's order of umap, tsne, then pca.
    """
    keys = list(adata.obsm.keys())
    if reduction is None:
        for want in _DEFAULT_REDUCTIONS:
            hits = [k for k in keys if want in k.lower()]
            if hits:
                return hits[0]
        raise ValueError("Unable to find a reduction matching one of umap, tsne or pca. Please pass `reduction`.")
    for candidate in (reduction, "X_" + reduction):
        if candidate in adata.obsm:
            return candidate
    lowered = {k.lower(): k for k in keys}
    for candidate in (reduction.lower(), "x_" + reduction.lower()):
        if candidate in lowered:
            return lowered[candidate]
    raise KeyError(f"Reduction '{reduction}' was not found in adata.obsm. Available keys are {keys}.")


def embedding(adata, reduction: str | None, dims: Sequence[int], profile: Profile) -> tuple[np.ndarray, list[str], str]:
    """Return the two embedding columns, their Seurat style names and the ``obsm`` key."""
    if len(dims) != 2 or any(int(d) != d or d < 1 for d in dims):
        raise ValueError("'dims' must be a two-length integer vector")
    key = find_reduction(adata, reduction)
    emb = np.asarray(adata.obsm[key])
    if max(dims) > emb.shape[1]:
        raise ValueError(f"Reduction '{key}' has only {emb.shape[1]} dimensions.")
    prefix = profile.reduction_key(reduction_name(key))
    names = [f"{prefix}{int(d)}" for d in dims]
    return emb[:, [int(d) - 1 for d in dims]].astype(float), names, key


def default_group(adata) -> str:
    """Pick the column that stands in for Seurat's active identity."""
    for name in _IDENT_CANDIDATES:
        if name in adata.obs:
            return name
    raise ValueError(
        "AnnData has no active identity. Pass `group_by` with the name of a column in adata.obs "
        "(none of 'seurat_clusters', 'leiden' or 'louvain' was found)."
    )


def _r_sort_key(value: str):
    return (value.casefold(), value.swapcase())


def as_factor(values: pd.Series) -> pd.Categorical:
    """Convert a column to a categorical with the level order R's ``factor`` gives."""
    if isinstance(values.dtype, pd.CategoricalDtype):
        return pd.Categorical(values.array)
    if pd.api.types.is_bool_dtype(values):
        labels = values.map({True: "TRUE", False: "FALSE"})
        return pd.Categorical(labels, categories=[lv for lv in ("FALSE", "TRUE") if (labels == lv).any()])
    if pd.api.types.is_numeric_dtype(values):
        uniq = np.sort(values.dropna().unique())
        names = [_r_number(v) for v in uniq]
        mapping = dict(zip(uniq, names, strict=False))
        return pd.Categorical(values.map(mapping), categories=names)
    text = values.astype(object)
    uniq = sorted({str(v) for v in text.dropna()}, key=_r_sort_key)
    return pd.Categorical(text.map(lambda v: None if v is None or v != v else str(v)), categories=uniq)


def _r_number(value) -> str:
    value = float(value)
    if value.is_integer():
        return str(int(value))
    return repr(round(value, 15)).rstrip("0").rstrip(".")


def groups(adata, group_by: str | None) -> tuple[pd.Categorical, str]:
    """Return the grouping factor and the name of the column it came from."""
    name = group_by if group_by is not None else default_group(adata)
    if name not in adata.obs:
        raise KeyError(f"'{name}' was not found in adata.obs.")
    return as_factor(adata.obs[name]), name


def _matrix(adata, layer: str | None, use_raw: bool | None):
    if layer is not None:
        if layer not in adata.layers:
            raise KeyError(f"Layer '{layer}' was not found in adata.layers.")
        return adata.layers[layer], adata.var_names
    if use_raw is None:
        use_raw = adata.raw is not None
    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True but adata.raw is empty.")
        return adata.raw.X, adata.raw.var_names
    return adata.X, adata.var_names


def _column(matrix, index: int) -> np.ndarray:
    col = matrix[:, index]
    if sparse.issparse(col):
        col = col.toarray()
    return np.asarray(col, dtype=float).ravel()


def _check_log_normalised(values: np.ndarray, name: str) -> None:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return
    if finite.min() < 0:
        warnings.warn(
            f"Values for '{name}' include negative numbers, so they look scaled. Seurat plots "
            "log-normalised data here. Pass `layer` to pick another matrix.",
            stacklevel=4,
        )
    elif finite.max() > 50 and np.all(finite == np.round(finite)):
        warnings.warn(
            f"Values for '{name}' look like raw counts. Seurat plots log-normalised data here. "
            "Pass `layer` to pick another matrix.",
            stacklevel=4,
        )


def fetch(
    adata, name: str, *, layer: str | None = None, use_raw: bool | None = None, profile: Profile | None = None, check: bool = True
) -> np.ndarray:
    """Fetch one variable per cell, like Seurat's ``FetchData``.

    The name can be a numeric column of ``adata.obs``, a gene, or an embedding
    column written the Seurat way, such as ``umap_1`` or ``PC_2``.
    """
    if name in adata.obs:
        col = adata.obs[name]
        if not pd.api.types.is_numeric_dtype(col) and not pd.api.types.is_bool_dtype(col):
            raise TypeError(f"'{name}' in adata.obs is not numeric.")
        return np.asarray(col, dtype=float)
    matrix, var_names = _matrix(adata, layer, use_raw)
    if name in var_names:
        values = _column(matrix, var_names.get_loc(name))
        if check and layer is None:
            _check_log_normalised(values, name)
        return values
    if use_raw is None and layer is None and name in adata.var_names:
        return _column(adata.X, adata.var_names.get_loc(name))
    match = re.fullmatch(r"(.+?_)(\d+)", name)
    if match and profile is not None:
        for key in adata.obsm.keys():
            if profile.reduction_key(reduction_name(key)).lower() == match.group(1).lower():
                emb = np.asarray(adata.obsm[key])
                idx = int(match.group(2)) - 1
                if idx < emb.shape[1]:
                    return emb[:, idx].astype(float)
    raise KeyError(f"'{name}' was not found among the genes, adata.obs columns or reductions.")


def cell_mask(adata, cells) -> np.ndarray:
    """Turn a list of cell names, positions or a boolean mask into a boolean mask."""
    n = adata.n_obs
    if cells is None:
        return np.ones(n, dtype=bool)
    arr = np.asarray(cells)
    if arr.dtype == bool:
        if arr.shape[0] != n:
            raise ValueError("A boolean `cells` mask must have one entry per cell.")
        return arr
    mask = np.zeros(n, dtype=bool)
    if np.issubdtype(arr.dtype, np.integer):
        mask[arr] = True
    else:
        mask[adata.obs_names.get_indexer(arr[np.isin(arr, adata.obs_names)])] = True
    return mask
