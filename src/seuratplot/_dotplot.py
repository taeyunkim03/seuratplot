"""DotPlot.

The numbers behind the plot are computed the way ``Seurat::DotPlot`` computes
them. The average is taken on the natural scale, ``mean(expm1(x))``, then log
transformed and scaled across groups for each feature and clipped. The percent
is the share of cells in the group with a value above zero.
"""

from __future__ import annotations

import re
import warnings
from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd

from . import _rmath
from ._breaks import extended_breaks, format_numbers
from ._color import to_hex
from ._data import as_factor, default_group, fetch
from ._ggplot import set_discrete_axis
from ._guides import Colorbar, Key, Legend, order_guides
from ._profile import Profile, get_profile
from ._rcolors import BREWER_7
from ._scatter import draw_points, new_plot

DEFAULT_COLS = ("lightgrey", "blue")


def _flatten_features(features) -> tuple[list[str], list[str] | None]:
    """Split a feature argument into the feature list and, for a named mapping, the group of each."""
    if isinstance(features, Mapping):
        names, group_of = [], []
        for group, members in features.items():
            members = [members] if isinstance(members, str) else list(members)
            names.extend(members)
            group_of.extend([str(group)] * len(members))
        return names, group_of
    if isinstance(features, str):
        return [features], None
    return list(features), None


def _pattern(head: str, names: Sequence[str], tail: str) -> re.Pattern:
    """Join names into a pattern as Seurat does, without escaping them, unless that is not a valid pattern."""
    try:
        return re.compile(head + "|".join(names) + tail)
    except re.error:
        return re.compile(head + "|".join(re.escape(n) for n in names) + tail)


def _ramp_rgb(first: str, second: str, n: int) -> list[str]:
    """``colorRampPalette(c(first, second))(n)``, a straight line in RGB with the channels cut to whole numbers."""
    a = np.array([int(to_hex(first)[i : i + 2], 16) for i in (1, 3, 5)], dtype=float)
    b = np.array([int(to_hex(second)[i : i + 2], 16) for i in (1, 3, 5)], dtype=float)
    out = []
    for t in _rmath.seq_len_out(0.0, 1.0, n):
        rgb = np.floor(a + (b - a) * t).astype(int)
        out.append("#{:02X}{:02X}{:02X}".format(*rgb))
    return out


def dot_plot_data(
    adata,
    features,
    *,
    cols=DEFAULT_COLS,
    col_min: float = -2.5,
    col_max: float = 2.5,
    dot_min: float = 0,
    idents=None,
    group_by: str | None = None,
    split_by: str | None = None,
    cluster_idents: bool = False,
    scale: bool = True,
    scale_min: float | None = None,
    scale_max: float | None = None,
    layer: str | None = None,
    use_raw: bool | None = None,
    profile: Profile | None = None,
) -> pd.DataFrame:
    """Return the table Seurat stores in ``DotPlot(...)$data``.

    The columns are ``avg.exp``, ``pct.exp``, ``features.plot``, ``id`` and
    ``avg.exp.scaled``, plus ``colors`` when ``split_by`` assigns a colour to
    each split and ``feature.groups`` when the features come as a mapping.
    """
    profile = profile or get_profile()
    names, group_of = _flatten_features(features)
    cols = [cols] if isinstance(cols, str) else list(cols)
    split_colors = split_by is not None and not any(c in BREWER_7 for c in cols)

    group_name = group_by if group_by is not None else default_group(adata)
    if group_name not in adata.obs:
        raise KeyError(f"'{group_name}' was not found in adata.obs.")
    group = as_factor(adata.obs[group_name])
    # Seurat walks the cells identity by identity, which fixes the order groups are first met in.
    try:
        walk = as_factor(adata.obs[default_group(adata)])
    except ValueError:
        walk = group
    keep = np.ones(adata.n_obs, dtype=bool)
    if idents is not None:
        wanted = {str(v) for v in ([idents] if isinstance(idents, str) else idents)}
        keep &= np.isin(np.asarray(group.astype(object), dtype=object).astype(str), list(wanted))
    walk_codes = np.asarray(walk.codes)
    keep &= walk_codes >= 0
    cells = (
        np.concatenate([np.flatnonzero(keep & (walk_codes == k)) for k in range(len(walk.categories))])
        if keep.any()
        else np.array([], dtype=int)
    )
    if cells.size == 0:
        raise ValueError("No cells found for the requested identities.")

    values = np.column_stack([fetch(adata, f, layer=layer, use_raw=use_raw, profile=profile)[cells] for f in names])
    codes = np.asarray(group.codes)[cells]
    present = [lv for k, lv in enumerate(group.categories) if np.any(codes == k)]
    ids = np.array([str(group.categories[k]) if k >= 0 else "NA" for k in codes], dtype=object)
    id_levels = [str(lv) for lv in present]

    splits = None
    if split_by is not None:
        if split_by not in adata.obs:
            raise KeyError(f"'{split_by}' was not found in adata.obs.")
        splits = np.asarray(adata.obs[split_by].astype(str))[cells]
        unique_splits = list(dict.fromkeys(splits.tolist()))
        if split_colors:
            if len(unique_splits) > len(cols):
                raise ValueError(f"Need to specify at least {len(unique_splits)} colors using the cols parameter")
            split_cols = dict(zip(unique_splits, cols[: len(unique_splits)], strict=True))
        ids = np.array([f"{a}_{b}" for a, b in zip(ids, splits, strict=True)], dtype=object)
        id_levels = [f"{lv}_{sp}" for lv in id_levels for sp in unique_splits]

    order_met = list(dict.fromkeys(ids.tolist()))
    avg = np.empty((len(order_met), len(names)))
    pct = np.empty((len(order_met), len(names)))
    for r, ident in enumerate(order_met):
        block = values[ids == ident]
        for c in range(len(names)):
            column = block[:, c]
            avg[r, c] = _rmath.r_mean(_rmath.expm1(column))
            pct[r, c] = np.count_nonzero(column > 0) / column.size

    if cluster_idents:
        mat = np.column_stack([avg, pct])
        scaled = np.column_stack([_rmath.r_scale(mat[:, c]) for c in range(mat.shape[1])])
        order = _rmath.hclust_order(scaled)
        id_levels = [id_levels[k] for k in order if k < len(id_levels)]

    if len(id_levels) == 1:
        scale = False
        warnings.warn("Only one identity present, the expression values will be not scaled", stacklevel=3)
    elif len(id_levels) < 5 and scale:
        warnings.warn("Scaling data with a low number of groups may produce misleading results", stacklevel=3)

    scaled = np.empty_like(avg)
    for c in range(len(names)):
        column = avg[:, c]
        if scale:
            z = _rmath.r_scale(_rmath.log1p(column) if profile.dotplot_log1p else column)
            z = np.where(z > col_max, col_max, z)
            z = np.where(z < col_min, col_min, z)
            scaled[:, c] = z
        else:
            scaled[:, c] = _rmath.log1p(column)

    table = pd.DataFrame(
        {
            "avg.exp": avg.ravel(),
            "pct.exp": pct.ravel(),
            "features.plot": pd.Categorical(np.tile(names, len(order_met)), categories=list(dict.fromkeys(names))),
            "id": pd.Categorical(np.repeat(order_met, len(names)), categories=id_levels),
            "avg.exp.scaled": scaled.ravel(),
        }
    )
    if split_colors:
        table["avg.exp.scaled"] = _rmath.cut_number(table["avg.exp.scaled"].to_numpy(), 20).astype(float)
        table.loc[table["avg.exp.scaled"] == 0, "avg.exp.scaled"] = np.nan
    below = table["pct.exp"] < dot_min
    table.loc[below, "pct.exp"] = np.nan
    table["pct.exp"] = table["pct.exp"] * 100
    if split_colors:
        ramps = {s: _ramp_rgb("grey", split_cols[s], 20) for s in unique_splits}
        # A row whose split cannot be worked out has no colour, which R's ramp treats as white.
        fallback = _ramp_rgb("grey", "white", 20)
        if profile.dotplot_split_by_identity:
            prefix = _pattern("^((", sorted(map(str, walk.categories), reverse=True), ")_)")
            names = [prefix.sub("", ident, count=1) for ident in table["id"].astype(str)]
        else:
            suffix = _pattern(".*_(", sorted(unique_splits, reverse=True), ")$")
            names = [suffix.sub(lambda m: m.group(1), ident, count=1) for ident in table["id"].astype(str)]
        colors = []
        for name, value in zip(names, table["avg.exp.scaled"], strict=True):
            colors.append(None if value != value else ramps.get(name, fallback)[int(value) - 1])
        table["colors"] = colors
    if scale_min is not None:
        table.loc[table["pct.exp"] < scale_min, "pct.exp"] = scale_min
    if scale_max is not None:
        table.loc[table["pct.exp"] > scale_max, "pct.exp"] = scale_max
    if group_of is not None:
        lookup = dict(zip(names, group_of, strict=True))
        table["feature.groups"] = pd.Categorical(
            [lookup[f] for f in table["features.plot"].astype(str)], categories=list(dict.fromkeys(group_of))
        )
    return table


def _size_scale(pct: np.ndarray, dot_scale: float, scale_by: str, scale_min, scale_max):
    """Map percent values to point sizes. Returns the mapper and the scale limits."""
    finite = pct[np.isfinite(pct)]
    lo = float(scale_min) if scale_min is not None else (float(finite.min()) if finite.size else 0.0)
    hi = float(scale_max) if scale_max is not None else (float(finite.max()) if finite.size else 0.0)

    def mapper(values):
        values = np.asarray(values, dtype=float)
        if hi == lo:
            unit = np.full(values.shape, 0.5)
        else:
            unit = (values - lo) / (hi - lo)
        unit = np.where((unit < -1e-12) | (unit > 1 + 1e-12), np.nan, unit)
        if scale_by == "size":
            unit = np.sqrt(np.clip(unit, 0, None))
        return unit * dot_scale

    return mapper, (lo, hi)


def dot_plot(
    adata,
    features,
    *,
    cols=DEFAULT_COLS,
    col_min: float = -2.5,
    col_max: float = 2.5,
    dot_min: float = 0,
    dot_scale: float = 6,
    idents=None,
    group_by: str | None = None,
    split_by: str | None = None,
    cluster_idents: bool = False,
    scale: bool = True,
    scale_by: str = "radius",
    scale_min: float | None = None,
    scale_max: float | None = None,
    layer: str | None = None,
    use_raw: bool | None = None,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Dot plot of average expression and percent of cells expressing, like ``Seurat::DotPlot``.

    Parameters
    ----------
    adata
        Annotated data matrix holding log-normalised values.
    features
        Genes or numeric ``adata.obs`` columns to show.
    cols
        Two colours for the low and high end of the gradient, or the name of one ColorBrewer
        palette. With ``split_by`` and no palette name, one colour per split.
    col_min, col_max
        Scaled averages are clipped to this range.
    dot_min
        Groups with a smaller fraction of expressing cells get no dot.
    dot_scale
        Size of the largest dot.
    idents
        Groups to include. The default is all of them.
    group_by
        Column of ``adata.obs`` to group cells by. The default is the first of
        ``seurat_clusters``, ``leiden`` and ``louvain`` that exists.
    split_by
        Column of ``adata.obs`` that splits every group into one row per value.
    cluster_idents
        Order the groups by hierarchical clustering of their averages and percentages.
    scale
        Scale the averages of each feature across groups.
    scale_by
        ``"radius"`` or ``"size"``. Whether the percent maps to the radius or the area of a dot.
    scale_min, scale_max
        Limits of the size scale in percent. The default is the range of the data.
    layer, use_raw
        Where to read expression from. The default is ``adata.raw`` if present, else ``adata.X``.
    figsize
        Figure size in inches when a new figure is made. The default is 7 by 7.
    ax
        Draw into this Axes instead of making a figure.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. The table behind the plot is available as ``seuratplot.plot_data(fig)``.
    """
    if scale_by not in ("radius", "size"):
        raise ValueError("'scale_by' must be either 'size' or 'radius'")
    profile = get_profile()
    table = dot_plot_data(
        adata,
        features,
        cols=cols,
        col_min=col_min,
        col_max=col_max,
        dot_min=dot_min,
        idents=idents,
        group_by=group_by,
        split_by=split_by,
        cluster_idents=cluster_idents,
        scale=scale,
        scale_min=scale_min,
        scale_max=scale_max,
        layer=layer,
        use_raw=use_raw,
        profile=profile,
    )
    cols = [cols] if isinstance(cols, str) else list(cols)
    split_colors = "colors" in table
    fig, ax, node = new_plot(ax, figsize, wrapped=False)
    node.data = table
    stroke = profile.point_stroke()
    feature_levels = list(table["features.plot"].cat.categories)
    id_levels = list(table["id"].cat.categories)
    x = table["features.plot"].cat.codes.to_numpy() + 1.0
    y = table["id"].cat.codes.to_numpy() + 1.0
    grouped = "feature.groups" in table
    if grouped:
        # Every group of features gets its own panel holding only its features.
        panel = table["feature.groups"].cat.codes.to_numpy()
        members = [
            [f for f in feature_levels if f in set(table.loc[panel == k, "features.plot"].astype(str))]
            for k in range(len(table["feature.groups"].cat.categories))
        ]
        local = np.array([members[k].index(f) for k, f in zip(panel, table["features.plot"].astype(str), strict=True)])
    pct = table["pct.exp"].to_numpy(float)
    size_of, size_limits = _size_scale(pct, dot_scale, scale_by, scale_min, scale_max)
    sizes = size_of(pct)

    value = table["avg.exp.scaled"].to_numpy(float)
    bar = None
    if split_colors:
        colors = list(table["colors"])
    else:
        finite = value[np.isfinite(value)]
        limits = (float(finite.min()), float(finite.max())) if finite.size else (0.0, 0.0)
        ramp = list(reversed(BREWER_7[cols[0]])) if len(cols) == 1 else [cols[0], cols[1]]
        if len(cols) == 1 and cols[0] not in BREWER_7:
            raise ValueError(f"Unknown palette {cols[0]}")
        mapped = _gradient(value, ramp, limits)
        colors = ["grey50" if c is None else c for c in mapped]
        bar = Colorbar(ramp, limits, title="Average Expression")

    show = np.isfinite(sizes) & (y > 0) & np.array([c is not None for c in colors])
    if grouped:
        # ggplot2 draws panel by panel.
        order = np.argsort(panel, kind="stable")
        x, y, sizes, show, panel, local = x[order], y[order], sizes[order], show[order], panel[order], local[order]
        colors = [colors[i] for i in order]
    points = None
    if show.any():
        points = draw_points(ax, x[show], y[show], [c for c, s in zip(colors, show, strict=True) if s], sizes[show], stroke)
    set_discrete_axis(ax, "x", feature_levels)
    set_discrete_axis(ax, "y", id_levels)
    if grouped:
        set_discrete_axis(ax, "x", [f for group in members for f in group])
        group_names = table["feature.groups"].cat.categories
        node.facets = [(str(name), len(group)) for name, group in zip(group_names, members, strict=True)]

        def reposition(ticks, points=points, panel=panel[show], local=local[show], y=y[show]):
            if points is not None:
                points.set_offsets(np.column_stack([[ticks[k][j] for k, j in zip(panel, local, strict=True)], y]))

        node.facet_reposition = reposition
    ax.set_xlabel("Features")
    ax.set_ylabel("Identity" if split_by is None else "Split Identity")

    lo, hi = size_limits
    if hi == lo:
        breaks = np.array([lo])
    else:
        breaks = extended_breaks(lo, hi, 5)
        breaks = breaks[(breaks >= lo - 1e-9 * (hi - lo)) & (breaks <= hi + 1e-9 * (hi - lo))]
    labels = format_numbers(breaks)
    keys = [Key(label, "black", size=float(s), stroke=stroke) for label, s in zip(labels, size_of(breaks), strict=True)]
    guides = [Legend(keys, title="Percent Expressed")]
    if bar is not None:
        guides.append(bar)
    node.guides = order_guides(guides, profile.hash_walker)
    return fig


def _gradient(values: np.ndarray, ramp: Sequence[str], limits: tuple[float, float]) -> list:
    from ._color import gradient_colors

    out = gradient_colors(np.where(np.isfinite(values), values, np.nan), ramp, limits)
    return [None if v != v else c for v, c in zip(values, out, strict=True)]
