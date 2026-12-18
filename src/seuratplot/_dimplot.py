"""Dimensional reduction plot, the counterpart of Seurat's ``DimPlot``."""

from __future__ import annotations

import re
from collections.abc import Sequence

import numpy as np
import pandas as pd

from . import _data
from ._color import to_hex
from ._ggplot import expand_limits
from ._guides import Legend
from ._patchwork import several
from ._profile import get_profile
from ._rrandom import RRandom
from ._scatter import (
    RASTER_THRESHOLD,
    ClusterLabel,
    LabelLayer,
    auto_point_size,
    discrete_points_and_keys,
    draw_points,
    draw_raster,
    new_plot,
)


def _safe_name(name: str) -> str:
    """Seurat renames a grouping column that ggplot2 could not use as a symbol."""
    if re.match(r"^\d", name):
        return "x" + name
    if "-" in name:
        return name.replace("-", ".")
    return name


def _set_highlight(cell_names, cells_highlight, sizes_highlight, cols_highlight, col_base, pt_size, raster):
    """Port of Seurat's highlight bookkeeping. Returns levels, values, sizes and colours."""
    if isinstance(cells_highlight, dict):
        names = list(cells_highlight.keys())
        groups = [list(v) for v in cells_highlight.values()]
    else:
        seq = list(cells_highlight)
        if seq and isinstance(seq[0], (list, tuple, np.ndarray, pd.Index)):
            groups = [list(g) for g in seq]
        else:
            groups = [seq]
        names = None
    index = pd.Index(cell_names)
    resolved = []
    for group in groups:
        arr = np.asarray(group)
        if arr.dtype.kind in "iu":
            arr = arr[arr < len(index)]
            resolved.append(index[arr])
        else:
            resolved.append(pd.Index(arr[np.isin(arr, index)]))
    keep = [i for i, g in enumerate(resolved) if len(g)]
    resolved = [resolved[i] for i in keep]
    names = [f"Group_{i + 1}" for i in range(len(resolved))] if names is None else [names[i] for i in keep]
    sizes_h = list(np.resize(np.atleast_1d(sizes_highlight).astype(float), len(resolved))) if resolved else []
    cols_h = list(np.resize(np.atleast_1d(cols_highlight), len(resolved))) if resolved else []
    colors = [col_base] + cols_h
    size = np.full(len(index), float(pt_size))
    highlight = np.full(len(index), None, dtype=object)
    for name, group, s in zip(names, resolved, sizes_h, strict=False):
        pos = index.get_indexer(group)
        highlight[pos] = name
        size[pos] = s
    if raster and sizes_h:
        size = np.full(len(index), sizes_h[0])
    present = sorted({h for h in highlight if h is not None})
    plot_order = present + (["Unselected"] if any(h is None for h in highlight) else [])
    highlight = np.array(["Unselected" if h is None else h for h in highlight], dtype=object)
    return plot_order, highlight, size, colors


def dim_plot(
    adata,
    dims: Sequence[int] = (1, 2),
    cells=None,
    cols=None,
    pt_size: float | None = None,
    reduction: str | None = None,
    group_by: str | None = None,
    order=None,
    shuffle: bool = False,
    seed: int = 1,
    label: bool = False,
    label_size: float = 4,
    label_color: str = "black",
    label_box: bool = False,
    repel: bool = False,
    alpha: float = 1,
    stroke_size: float | None = None,
    cells_highlight=None,
    cols_highlight="#DE2D26",
    sizes_highlight: float = 1,
    na_value: str = "grey50",
    raster: bool | None = None,
    raster_dpi: tuple[int, int] = (512, 512),
    split_by: str | None = None,
    ncol: int | None = None,
    combine: bool = True,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Plot cells on a dimensional reduction, coloured by group.

    Mirrors ``Seurat::DimPlot``. Arguments keep Seurat's names with dots turned
    into underscores, and the defaults are Seurat's.

    Parameters
    ----------
    adata
        AnnData object.
    dims
        The two dimensions to plot, counted from 1.
    cells
        Cells to plot, as names, positions or a boolean mask. Default is all cells.
    cols
        Colours. A list in level order, a dict keyed by level, the name of a
        qualitative ColorBrewer palette, or one of Seurat's palette names
        (``alphabet``, ``alphabet2``, ``glasbey``, ``polychrome``, ``stepped``).
        Default is ggplot2's hue palette.
    pt_size
        Point size. Default is ``min(1583 / n_cells, 1)``.
    reduction
        Reduction to use, for example ``"umap"`` or ``"X_umap"``. Default
        searches for umap, then tsne, then pca.
    group_by
        Column of ``adata.obs`` to colour by. Default is the first of
        ``seurat_clusters``, ``leiden`` and ``louvain`` that exists.
    order
        ``True`` to draw groups in level order, or a list of groups to draw on top.
    shuffle, seed
        Draw cells in the random order Seurat uses for the same seed.
    label, label_size, label_color, label_box
        Label each group at the median of its cells.
    repel
        Move the labels apart the way ggrepel does. ggrepel starts from R's random numbers. With
        ``shuffle`` the result matches R as it is. Without it, it matches R after ``set.seed(seed)``
        was called right before the plot was printed.
    alpha, stroke_size
        Opacity and outline width of the points.
    cells_highlight, cols_highlight, sizes_highlight
        Cells to highlight (a list, or a dict of named lists), with their
        colours and sizes.
    na_value
        Colour for cells without a group.
    raster, raster_dpi
        Draw points as a fixed size bitmap. Default is on above 100,000 cells.
    split_by
        Column of ``adata.obs`` that splits the plot into one panel per value.
    ncol
        Number of columns. With ``split_by`` and one grouping it arranges the split panels.
        With several groupings it arranges the plots.
    combine
        With several groupings in ``group_by``, return one figure. ``False`` returns a list.
    figsize
        Figure size in inches. Default is 7 by 7, the size of R's default device.
    ax
        Draw into an existing Axes instead of a new figure.

    Returns
    -------
    matplotlib.figure.Figure
    """
    profile = get_profile()
    if group_by is not None and not isinstance(group_by, str) and len(group_by) > 1:

        def one(name, ax, figsize):
            return dim_plot(
                adata,
                dims=dims,
                cells=cells,
                cols=cols,
                pt_size=pt_size,
                reduction=reduction,
                group_by=name,
                order=order,
                shuffle=shuffle,
                seed=seed,
                label=label,
                label_size=label_size,
                label_color=label_color,
                label_box=label_box,
                repel=repel,
                alpha=alpha,
                stroke_size=stroke_size,
                cells_highlight=cells_highlight,
                cols_highlight=cols_highlight,
                sizes_highlight=sizes_highlight,
                na_value=na_value,
                raster=raster,
                raster_dpi=raster_dpi,
                split_by=split_by,
                figsize=figsize,
                ax=ax,
            )

        return several(list(group_by), one, ncol=1 if split_by is not None else ncol, combine=combine, figsize=figsize, ax=ax)
    if group_by is not None and not isinstance(group_by, str):
        group_by = list(group_by)[0]
    emb, axis_names, _ = _data.embedding(adata, reduction, dims, profile)
    factor, group_name = _data.groups(adata, group_by)
    mask = _data.cell_mask(adata, cells)
    split = None
    if split_by is not None:
        if split_by not in adata.obs:
            raise KeyError(f"'{split_by}' was not found in adata.obs.")
        split_factor = _data.as_factor(adata.obs[split_by])
        mask = mask & (np.asarray(split_factor.codes) >= 0)
        split = np.asarray(split_factor.codes)[mask]
    cell_names = np.asarray(adata.obs_names)[mask]
    x, y = emb[mask, 0], emb[mask, 1]
    levels = [str(c) for c in factor.categories]
    values = np.array([None if c < 0 else levels[c] for c in factor.codes[mask]], dtype=object)
    n = len(x)

    # R's random stream from here on. Shuffling takes from it first, repelled labels after.
    stream = RRandom(seed)
    if shuffle:
        perm = stream.sample(n)
        x, y, values, cell_names = x[perm], y[perm], values[perm], cell_names[perm]
        split = split[perm] if split is not None else None

    use_raster = raster if raster is not None else n > RASTER_THRESHOLD
    ordered_raster = bool(use_raster) and order is not None and order is not False
    size = pt_size if pt_size is not None else auto_point_size(n, use_raster)
    stroke = stroke_size if stroke_size is not None else profile.dimplot_stroke()

    title = _safe_name(group_name) if group_by is not None else None
    if cells_highlight is not None:
        base = to_hex(cols[0]) if cols is not None and not isinstance(cols, (str, dict)) else "#C3C3C3"
        order, values, size, cols = _set_highlight(
            cell_names, cells_highlight, sizes_highlight, cols_highlight, base, size, use_raster
        )
        levels = list(order)
        title = "highlight" if group_by is not None else None

    size = np.broadcast_to(np.asarray(size, dtype=float), (n,)).copy()
    if order is not None and order is not False:
        if order is True:
            code = np.array([levels.index(v) if v is not None else -1 for v in values])
            idx = np.lexsort((np.arange(n), code, code >= 0))
        else:
            wanted = [str(o) for o in order]
            seen = list(dict.fromkeys(v for v in values if v is not None))
            levels = list(reversed(wanted + [u for u in seen if u not in wanted]))
            code = np.array([levels.index(v) if v in levels else len(levels) for v in values])
            idx = np.argsort(code, kind="stable")
        x, y, values, size, cell_names = x[idx], y[idx], values[idx], size[idx], cell_names[idx]
        split = split[idx] if split is not None else None

    # The bitmap layer used in raster mode draws its legend keys with a fixed outline of 0.5.
    key_stroke = 0.5 if (use_raster and not ordered_raster) else stroke
    colors, drawn, keys = discrete_points_and_keys(values, levels, cols, na_value, 3, key_stroke, key_alpha=1)

    fig, ax, node = new_plot(ax, figsize, wrapped=True)
    xlim = expand_limits(float(np.min(x)), float(np.max(x)))
    ylim = expand_limits(float(np.min(y)), float(np.max(y)))
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xlabel(axis_names[0])
    ax.set_ylabel(axis_names[1])
    if title:
        ax.set_title(title)
    for artist in (ax.xaxis.label, ax.yaxis.label, ax.title):
        artist.set_visible(False)

    panels = [(ax, np.ones(n, dtype=bool))]
    if split is not None:
        used = [k for k in range(len(split_factor.categories)) if np.any(split == k)]
        columns = len(used) if ncol is None else ncol
        axes = node.wrap_panels([split_factor.categories[k] for k in used], columns)
        panels = [(a, split == k) for a, k in zip(axes, used, strict=True)]
    for target, member in panels:
        show = drawn & member
        if not show.any():
            continue
        target.set_xlim(xlim)
        target.set_ylim(ylim)
        px, py, pc, ps = x[show], y[show], list(colors[show]), size[show]
        if use_raster and not ordered_raster:
            draw_raster(target, px, py, pc, alpha, xlim, ylim, raster_dpi, float(size[0]))
        else:
            draw_points(target, px, py, pc, ps, stroke, alpha, rasterized=ordered_raster)
    node.guides = [Legend(keys)]

    if label:
        for index, (_, member) in enumerate(panels):
            labels = []
            for lv in dict.fromkeys(v for v in values if v is not None):
                sel = (values == lv) & member
                if not sel.any():
                    continue
                first = colors[int(np.argmax(values == lv))] or to_hex(na_value)
                labels.append(
                    ClusterLabel(
                        float(np.median(x[sel])),
                        float(np.median(y[sel])),
                        lv,
                        label_size,
                        label_color,
                        box_fill=first if label_box else None,
                    )
                )
            layer = LabelLayer(node, labels, profile, repel=stream if repel else None)
            if split is not None:
                layer.panel = index
            node.layers.append(layer)
    return fig
