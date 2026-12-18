"""Feature plots, the counterparts of Seurat's ``FeaturePlot``, ``FeatureScatter`` and ``ElbowPlot``."""

from __future__ import annotations

import math
import re
import warnings
from collections.abc import Sequence

import numpy as np

from . import _data
from ._color import gradient_colors
from ._ggplot import expand_limits
from ._guides import Colorbar, Legend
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


def _set_quantile(cutoff, values: np.ndarray) -> float:
    """Seurat's ``SetQuantile``. ``"q10"`` means the 10th percentile of the positive values."""
    if isinstance(cutoff, str) and re.fullmatch(r"q[0-9]{1,2}", cutoff):
        positive = values[values > 0]
        return float(np.quantile(positive, float(cutoff[1:]) / 100)) if positive.size else float("nan")
    return float(cutoff)


def _r_cut_codes(values: np.ndarray, k: int) -> np.ndarray:
    """Bin numbers like ``as.numeric(cut(x, breaks = k))`` in R."""
    lo, hi = float(values.min()), float(values.max())
    dx = hi - lo
    if dx == 0:
        dx = abs(lo) if lo != 0 else 1.0
        edges = np.linspace(lo - dx / 1000, hi + dx / 1000, k + 1)
    else:
        edges = np.linspace(lo, hi, k + 1)
        edges[0] = lo - dx / 1000
        edges[-1] = hi + dx / 1000
    return np.clip(np.searchsorted(edges, values, side="left"), 1, k).astype(float)


def _r_number_text(value: float) -> str:
    return f"{value:.15g}"


def _per_feature(cutoff, n: int) -> list:
    """One cutoff per feature. A single value is used for every feature, as in Seurat."""
    if cutoff is None or isinstance(cutoff, str | int | float):
        return [cutoff] * n
    cutoff = list(cutoff)
    if len(cutoff) == 1:
        return cutoff * n
    if len(cutoff) != n:
        raise ValueError("There must be the same number of minimum and maximum cutoffs as there are features.")
    return cutoff


def feature_plot(
    adata,
    features,
    dims: Sequence[int] = (1, 2),
    cells=None,
    cols: Sequence[str] | None = None,
    pt_size: float | None = None,
    alpha: float = 1,
    stroke_size: float | None = None,
    order: bool = False,
    min_cutoff=None,
    max_cutoff=None,
    reduction: str | None = None,
    split_by: str | None = None,
    keep_scale: str | None = "feature",
    layer: str | None = None,
    use_raw: bool | None = None,
    blend: bool = False,
    blend_threshold: float = 0.5,
    label: bool = False,
    label_size: float = 4,
    label_color: str = "black",
    repel: bool = False,
    group_by: str | None = None,
    ncol: int | None = None,
    combine: bool = True,
    raster: bool | None = None,
    raster_dpi: tuple[int, int] = (512, 512),
    seed: int = 1,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Colour cells on a dimensional reduction by one or more features.

    Mirrors ``Seurat::FeaturePlot``.

    Parameters
    ----------
    adata
        AnnData object.
    features
        One or more genes, numeric columns of ``adata.obs`` or embedding columns such as ``PC_1``.
    dims, cells, reduction
        As in :func:`dim_plot`.
    cols
        Two colours for low and high values. More than two colours bin the values, as Seurat does.
        With ``blend`` it is three colours, for cells without either feature and for each feature.
    pt_size, alpha, stroke_size
        Point size, opacity and outline width.
    order
        Draw cells in order of expression so high values are on top.
    min_cutoff, max_cutoff
        Lower and upper limits. A number, or a quantile of the positive values such as ``"q10"``.
        One value for all features or one per feature.
    split_by
        Column of ``adata.obs``. Gives a grid with one row per feature and one column per value.
    keep_scale
        ``"feature"`` uses one colour scale per feature across the split panels. ``"all"`` uses one
        scale for every panel. ``None`` scales each panel on its own.
    layer, use_raw
        Where to read expression from. Default follows scanpy, ``adata.raw`` when it exists, else ``adata.X``.
    blend, blend_threshold
        Show two features and their overlap. See :func:`blend_plot` details in the documentation.
    label, label_size, label_color, group_by
        Label groups at their medians. ``group_by`` picks the grouping, default the active identity.
    repel, seed
        Move the labels apart the way ggrepel does. ggrepel starts from R's random numbers,
        so the result matches R after ``set.seed(seed)`` was called right before the plot was printed.
    ncol
        Number of columns when several features are drawn without ``split_by``.
    combine
        Return one figure. ``False`` returns a list with one figure per panel.
    raster, raster_dpi, figsize, ax
        As in :func:`dim_plot`.

    Returns
    -------
    matplotlib.figure.Figure, or a list of figures with ``combine=False``
    """
    features = [features] if isinstance(features, str) else list(features)
    if keep_scale not in (None, "feature", "all"):
        raise ValueError("keep_scale must be 'feature', 'all' or None")
    if blend:
        from ._blend import blend_plot

        return blend_plot(
            adata,
            features,
            dims=dims,
            cells=cells,
            cols=cols,
            pt_size=pt_size,
            alpha=alpha,
            stroke_size=stroke_size,
            order=order,
            min_cutoff=min_cutoff,
            max_cutoff=max_cutoff,
            reduction=reduction,
            split_by=split_by,
            layer=layer,
            use_raw=use_raw,
            blend_threshold=blend_threshold,
            label=label,
            label_size=label_size,
            label_color=label_color,
            repel=repel,
            seed=seed,
            group_by=group_by,
            combine=combine,
            raster=raster,
            raster_dpi=raster_dpi,
            figsize=figsize,
            ax=ax,
        )
    cols = ["lightgrey", "blue"] if cols is None else list(cols)
    if len(cols) < 2:
        raise NotImplementedError("A single palette name for `cols` is not supported yet. Pass two or more colours.")
    profile = get_profile()
    emb, axis_names, _ = _data.embedding(adata, reduction, dims, profile)
    mask = _data.cell_mask(adata, cells)
    split_levels: list[str] = [""]
    split = np.zeros(int(mask.sum()), dtype=int)
    if split_by is not None:
        if split_by not in adata.obs:
            raise KeyError(f"'{split_by}' was not found in adata.obs.")
        split_factor = _data.as_factor(adata.obs[split_by])
        mask = mask & (np.asarray(split_factor.codes) >= 0)
        codes = np.asarray(split_factor.codes)[mask]
        used = [k for k in range(len(split_factor.categories)) if np.any(codes == k)]
        split_levels = [str(split_factor.categories[k]) for k in used]
        split = np.searchsorted(used, codes)
    x, y = emb[mask, 0], emb[mask, 1]
    n = len(x)
    xlim = expand_limits(math.floor(x.min()), math.ceil(x.max()))
    ylim = expand_limits(math.floor(y.min()), math.ceil(y.max()))

    data = {}
    lows, highs = _per_feature(min_cutoff, len(features)), _per_feature(max_cutoff, len(features))
    for name, low, high in zip(features, lows, highs, strict=True):
        values = _data.fetch(adata, name, layer=layer, use_raw=use_raw, profile=profile)[mask].astype(float)
        lo = float(values.min()) if low is None else _set_quantile(low, values)
        hi = float(values.max()) if high is None else _set_quantile(high, values)
        values = np.clip(values, lo, hi)
        if len(cols) != 2:
            # Seurat 5 always uses two bins here, whatever the number of colours.
            bins = len(cols) if profile.feature_bins_follow_colors else 2
            values = np.zeros(n) if np.all(values == 0) else _r_cut_codes(values, bins)
        data[name] = values
    everything = np.concatenate(list(data.values()))
    shared = (float(everything.min()), float(everything.max()))

    ident = None
    # R's random stream as it stands when the plot is printed. Without a split, FeaturePlot has
    # by then drawn five letters for a column name it makes up.
    stream = RRandom(seed)
    if split_by is None:
        for remaining in range(26, 21, -1):
            stream._unif_index(remaining)
    if label:
        factor, _ = _data.groups(adata, group_by)
        levels = [str(c) for c in factor.categories]
        ident = np.array([None if c < 0 else levels[c] for c in factor.codes[mask]], dtype=object)
    splitting = split_by is not None

    def one(key, ax, figsize):
        name, level = key
        member = split == level
        values = data[name][member]
        xs, ys = x[member], y[member]
        m = len(xs)
        if keep_scale == "all":
            limits = shared
        elif keep_scale == "feature":
            limits = (float(data[name].min()), float(data[name].max()))
        else:
            limits = (float(values.min()), float(values.max()))
        ramp = cols
        if keep_scale is None and len(np.unique(values)) == 1 and values[0] == 0:
            ramp = [cols[0], cols[0]]
        use_raster = raster if raster is not None else m > RASTER_THRESHOLD
        ordered_raster = bool(use_raster) and bool(order)
        size = pt_size if pt_size is not None else auto_point_size(m, use_raster)
        stroke = stroke_size if stroke_size is not None else profile.dimplot_stroke()
        idx = np.arange(m)
        if order:
            idx = np.lexsort((np.arange(m), values, ~np.isnan(values)))
        colors = np.array(gradient_colors(values, ramp, limits), dtype=object)

        fig, ax, node = new_plot(ax, figsize, wrapped=True)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xlabel(axis_names[0])
        ax.set_ylabel(axis_names[1])
        if splitting:
            # Seurat resets the theme of these panels, which puts the title back on the left
            # before the split names are centred again.
            first_row = name == features[0] or len(features) == 1
            ax.set_title(split_levels[level] if first_row else "")
            node.reserve_title = True
            node.right_title = name if level == len(split_levels) - 1 else ""
            node.show_legend = False
        else:
            ax.set_title(name)
        if use_raster and not ordered_raster:
            draw_raster(ax, xs[idx], ys[idx], list(colors[idx]), alpha, xlim, ylim, raster_dpi, float(size))
        else:
            draw_points(ax, xs[idx], ys[idx], list(colors[idx]), size, stroke, alpha, rasterized=ordered_raster)
        node.guides = [Colorbar(cols, limits)]
        if label:
            who = ident[member][idx]
            px, py = xs[idx], ys[idx]
            labels = [
                ClusterLabel(float(np.median(px[who == lv])), float(np.median(py[who == lv])), lv, label_size, label_color)
                for lv in dict.fromkeys(v for v in who if v is not None)
            ]
            node.layers.append(LabelLayer(node, labels, profile, repel=stream if repel else None))
        return fig

    if not splitting:
        keys = [(name, 0) for name in features]
        if len(keys) == 1:
            return one(keys[0], ax, figsize)
        if ncol is None:
            ncol = 4 if len(features) > 9 else 3 if len(features) > 6 else 2
        return several(keys, one, ncol=ncol, combine=combine, figsize=figsize, ax=ax)
    if not combine:
        # Seurat returns these split by split.
        keys = [(name, level) for level in range(len(split_levels)) for name in features]
        return several(keys, one, ncol=None, combine=False, figsize=figsize, ax=ax)
    keys = [(name, level) for name in features for level in range(len(split_levels))]
    return several(keys, one, ncol=len(split_levels), nrow=len(features), combine=True, figsize=figsize, ax=ax, legend=False)


def feature_scatter(
    adata,
    feature1: str,
    feature2: str,
    cells=None,
    shuffle: bool = False,
    seed: int = 1,
    group_by: str | None = None,
    cols=None,
    pt_size: float = 1,
    layer: str | None = None,
    use_raw: bool | None = None,
    plot_cor: bool = True,
    raster: bool | None = None,
    raster_dpi: tuple[int, int] = (512, 512),
    split_by: str | None = None,
    ncol: int | None = None,
    combine: bool = True,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Scatter plot of two features, coloured by group, with their correlation as the title.

    Mirrors ``Seurat::FeatureScatter``.

    Parameters
    ----------
    adata
        AnnData object.
    feature1, feature2
        Features for the x and y axes. Genes, numeric ``adata.obs`` columns or embedding columns.
    cells
        Cells to plot. Default is all cells.
    shuffle, seed
        Draw cells in the random order Seurat uses for the same seed.
    group_by
        Column of ``adata.obs`` to colour by, or several columns for one plot each.
        Default is the active identity.
    combine
        With several groupings, return one figure. ``False`` returns a list.
    cols
        Colours, as in :func:`dim_plot`.
    pt_size
        Point size.
    layer, use_raw
        Where to read expression from.
    plot_cor
        Show the Pearson correlation as the title.
    split_by, ncol
        Column of ``adata.obs`` that splits the plot into panels, and the number of panel columns.
    raster, raster_dpi, figsize, ax
        As in :func:`dim_plot`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    profile = get_profile()
    if group_by is not None and not isinstance(group_by, str):
        names = list(dict.fromkeys(group_by))
        if len(names) > 1:

            def one(name, ax, figsize):
                return feature_scatter(
                    adata,
                    feature1,
                    feature2,
                    cells=cells,
                    shuffle=shuffle,
                    seed=seed,
                    group_by=name,
                    cols=cols,
                    pt_size=pt_size,
                    layer=layer,
                    use_raw=use_raw,
                    plot_cor=plot_cor,
                    raster=raster,
                    raster_dpi=raster_dpi,
                    split_by=split_by,
                    figsize=figsize,
                    ax=ax,
                )

            return several(names, one, ncol=len(names), combine=combine, figsize=figsize, ax=ax)
        group_by = names[0]
    mask = _data.cell_mask(adata, cells)
    x = _data.fetch(adata, feature1, layer=layer, use_raw=use_raw, profile=profile)[mask]
    y = _data.fetch(adata, feature2, layer=layer, use_raw=use_raw, profile=profile)[mask]
    factor, _ = _data.groups(adata, group_by)
    split = None
    if split_by is not None:
        if split_by not in adata.obs:
            raise KeyError(f"'{split_by}' was not found in adata.obs.")
        split_factor = _data.as_factor(adata.obs[split_by])
        keep = (np.asarray(split_factor.codes) >= 0)[mask]
        x, y = x[keep], y[keep]
        mask = mask & (np.asarray(split_factor.codes) >= 0)
        split = np.asarray(split_factor.codes)[mask]
    levels = [str(c) for c in factor.categories]
    values = np.array([None if c < 0 else levels[c] for c in factor.codes[mask]], dtype=object)
    n = len(x)
    if shuffle:
        perm = RRandom(seed).sample(n)
        x, y, values = x[perm], y[perm], values[perm]
        split = split[perm] if split is not None else None

    use_raster = raster if raster is not None else n > RASTER_THRESHOLD
    stroke = profile.point_stroke()
    key_stroke = 0.5 if use_raster else stroke
    colors, drawn, keys = discrete_points_and_keys(values, levels, cols, "grey50", pt_size, key_stroke)

    fig, ax, node = new_plot(ax, figsize, wrapped=False)
    xlim = expand_limits(float(np.min(x)), float(np.max(x)))
    ylim = expand_limits(float(np.min(y)), float(np.max(y)))
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xlabel(feature1)
    ax.set_ylabel(feature2)
    if plot_cor:
        with np.errstate(invalid="ignore", divide="ignore"):
            r = float(np.corrcoef(x, y)[0, 1])
        ax.set_title("NA" if np.isnan(r) else _r_number_text(round(r, 2) + 0.0))
    # Without the correlation Seurat passes an empty title, which still takes up its row.
    node.reserve_title = True

    panels = [(ax, np.ones(n, dtype=bool))]
    if split is not None:
        used = [k for k in range(len(split_factor.categories)) if np.any(split == k)]
        axes = node.wrap_panels([split_factor.categories[k] for k in used], len(used) if ncol is None else ncol)
        panels = [(a, split == k) for a, k in zip(axes, used, strict=True)]
    for target, member in panels:
        show = drawn & member
        if not show.any():
            continue
        target.set_xlim(xlim)
        target.set_ylim(ylim)
        px, py, pc = x[show], y[show], list(colors[show])
        if use_raster:
            draw_raster(target, px, py, pc, None, xlim, ylim, raster_dpi, float(pt_size))
        else:
            draw_points(target, px, py, pc, pt_size, stroke, None)
    node.guides = [Legend(keys, title="Identity")]
    return fig


def elbow_plot(
    adata,
    ndims: int = 20,
    reduction: str = "pca",
    plot_type: str = "stdev",
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Plot the standard deviation of each principal component.

    Mirrors ``Seurat::ElbowPlot``.

    Parameters
    ----------
    adata
        AnnData object with ``adata.uns[reduction]["variance"]``, as written by ``scanpy.pp.pca``.
    ndims
        Number of components to show.
    reduction
        Name of the reduction.
    plot_type
        ``"stdev"``, ``"variance"`` (percent of variance per component) or ``"cumulative_variance"``.
    figsize, ax
        As in :func:`dim_plot`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if plot_type not in ("stdev", "variance", "cumulative_variance"):
        raise ValueError("plot_type must be 'stdev', 'variance' or 'cumulative_variance'")
    if not isinstance(ndims, (int, np.integer)) or ndims < 1:
        raise ValueError("'ndims' must be a single positive integer")
    profile = get_profile()
    name = _data.reduction_name(reduction)
    info = adata.uns.get(name)
    if info is None or "variance" not in info:
        raise ValueError(f"No standard deviation info stored for {reduction}")
    stdev = np.sqrt(np.asarray(info["variance"], dtype=float))
    if ndims > len(stdev):
        warnings.warn(f"The object only has information for {len(stdev)} dimensions", stacklevel=2)
        ndims = len(stdev)
    if plot_type == "stdev":
        ylabel, yv = "Standard Deviation", stdev[:ndims]
    else:
        pct = stdev**2 / np.sum(stdev**2) * 100
        if plot_type == "variance":
            ylabel, yv = "Percentage of Variance Explained", pct[:ndims]
        else:
            ylabel, yv = "Cumulative % Variance Explained", np.cumsum(pct)[:ndims]
    xv = np.arange(1, ndims + 1, dtype=float)

    fig, ax, node = new_plot(ax, figsize, wrapped=False)
    ax.set_xlim(expand_limits(1.0, float(ndims)))
    ax.set_ylim(expand_limits(float(yv.min()), float(yv.max())))
    ax.set_xlabel(profile.reduction_key(name).rstrip("_"))
    ax.set_ylabel(ylabel)
    draw_points(ax, xv, yv, ["black"] * ndims, profile.point_size(), profile.point_stroke(), None)
    return fig
