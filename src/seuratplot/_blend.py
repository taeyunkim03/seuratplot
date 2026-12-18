"""Two features and their overlap on one page, as ``FeaturePlot(blend = TRUE)`` shows them."""

from __future__ import annotations

import math

import numpy as np
from matplotlib import colors as mcolors
from matplotlib import ticker as mticker

from . import _data
from ._color import to_rgba
from ._ggplot import expand_limits
from ._patchwork import several
from ._profile import get_profile
from ._rrandom import RRandom
from ._scatter import RASTER_THRESHOLD, ClusterLabel, LabelLayer, auto_point_size, draw_points, draw_raster, new_plot

_DEFAULT = ("lightgrey", "#ff0000", "#00ff00")


def blend_matrix(n: int = 10, threshold: float = 0.5, two_colors=("#ff0000", "#00ff00"), negative="black") -> np.ndarray:
    """Seurat's ``BlendMatrix``. Entry ``[i, j]`` is the colour for level ``i`` of the first
    feature and level ``j`` of the second, as a hex string."""
    if not 0 <= threshold <= 1:
        raise ValueError("blend_threshold must be between 0 and 1")
    c0 = np.round(np.array(to_rgba(negative)[:3]) * 255)
    c1 = np.round(np.array(to_rgba(two_colors[0])[:3]) * 255)
    c2 = np.round(np.array(to_rgba(two_colors[1])[:3]) * 255)

    def sigmoid(x: float) -> float:
        return 1 / (1 + math.exp(-x))

    c_min = sigmoid(5 * (1 / n - threshold))
    c_max = sigmoid(5 * (1 - threshold))
    len1 = math.sqrt(float(((c1 - c0) ** 2).sum()))
    len2 = math.sqrt(float(((c2 - c0) ** 2).sum()))
    unit1, unit2 = (c1 - c0) / len1, (c2 - c0) / len2
    out = np.empty((n, n), dtype=object)
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            w1 = (sigmoid(5 * (i / n - threshold)) - c_min) / (c_max - c_min)
            w2 = (sigmoid(5 * (j / n - threshold)) - c_min) / (c_max - c_min)
            w0 = (sigmoid(5 * ((i + j) / (2 * n) - threshold)) - c_min) / (c_max - c_min)
            blend = (
                unit1 * w1 * (i - 1) * len1 / (n - 1)
                + unit2 * w2 * (j - 1) * len2 / (n - 1)
                + (i - 1) * (j - 1) * w0 * c0 / (n - 1) ** 2
                + c0
            )
            blend = np.clip(blend, 0, 255)
            # R drops the fraction when it writes these as a colour.
            out[i - 1, j - 1] = "#" + "".join(f"{int(v):02X}" for v in blend)
    return out


def _levels(values: np.ndarray) -> np.ndarray:
    """Seurat's ``BlendExpression`` for one feature. Levels 0 to 9."""
    lo, hi = float(values.min()), float(values.max())
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.round(9 * (values - lo) / (hi - lo)).astype(int)


class _MapLayer:
    """The colour key of a blend plot, one cell per pair of levels."""

    clip = True

    def __init__(self, node, image):
        self.node = node
        self.image = image

    def draw(self, x0: float, y0: float, w: float, h: float, painter=None) -> None:
        (painter or self.node.painter).cells(x0, y0, w, h, self.image)


def blend_plot(
    adata,
    features,
    *,
    dims,
    cells,
    cols,
    pt_size,
    alpha,
    stroke_size,
    order,
    min_cutoff,
    max_cutoff,
    reduction,
    split_by,
    layer,
    use_raw,
    blend_threshold,
    label,
    label_size,
    label_color,
    repel,
    seed,
    group_by,
    combine,
    raster,
    raster_dpi,
    figsize,
    ax,
):
    """Draw the four panels of a blended feature plot. See :func:`feature_plot`."""
    from ._featureplot import _per_feature, _r_cut_codes, _set_quantile

    if len(features) != 2:
        raise ValueError("Blending feature plots only works with two features")
    if split_by is not None:
        raise NotImplementedError("blend=True together with split_by is not supported yet.")
    cols = list(_DEFAULT) if cols is None else list(cols)
    if len(cols) == 0:
        cols = list(_DEFAULT)
    elif len(cols) == 1:
        cols = cols + list(_DEFAULT[1:])
    elif len(cols) == 2:
        cols = [_DEFAULT[0]] + cols
    cols = cols[:3]
    profile = get_profile()
    emb, axis_names, _ = _data.embedding(adata, reduction, dims, profile)
    mask = _data.cell_mask(adata, cells)
    x, y = emb[mask, 0], emb[mask, 1]
    n = len(x)
    xlim = expand_limits(math.floor(x.min()), math.ceil(x.max()))
    ylim = expand_limits(math.floor(y.min()), math.ceil(y.max()))

    digits = []
    lows, highs = _per_feature(min_cutoff, 2), _per_feature(max_cutoff, 2)
    for name, low, high in zip(features, lows, highs, strict=True):
        values = _data.fetch(adata, name, layer=layer, use_raw=use_raw, profile=profile)[mask].astype(float)
        lo = float(values.min()) if low is None else _set_quantile(low, values)
        hi = float(values.max()) if high is None else _set_quantile(high, values)
        values = np.clip(values, lo, hi)
        # With three colours Seurat 5 first splits every feature into a low and a high half.
        # Seurat 4 makes three groups.
        bins = 3 if profile.feature_bins_follow_colors else 2
        values = np.zeros(n) if np.all(values == 0) else _r_cut_codes(values, bins)
        if float(values.mean()) == 0:
            raise ValueError(f"The following features have no value: {name}")
        digits.append(_levels(values))
    matrix = blend_matrix(10, blend_threshold, cols[1:3], cols[0])
    names = [features[0], features[1], f"{features[0]}_{features[1]}"]
    point_cols = [matrix[digits[0], 0], matrix[0, digits[1]], matrix[digits[0], digits[1]]]
    rank = [digits[0], digits[1], digits[0] + 10 * digits[1]]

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

    def one(k, ax, figsize):
        if k == 3:
            fig, ax, node = new_plot(ax, figsize, wrapped=True)
            ax.set_xlim(0.5, 10.5)
            ax.set_ylim(0.5, 10.5)
            ax.xaxis.set_major_locator(mticker.FixedLocator([2, 4, 6, 8, 10]))
            ax.xaxis.set_major_formatter(mticker.FixedFormatter(["2", "4", "6", "8", "10"]))
            ax.set_xlabel(features[0])
            ax.set_ylabel(features[1])
            ax.set_title(f"Color threshold: {blend_threshold:.15g}")
            node.title_hjust = 0.0
            node.right_title = ""
            rgba = np.array([[mcolors.to_rgba(matrix[i, j]) for i in range(10)] for j in range(9, -1, -1)])
            node.layers.append(_MapLayer(node, np.round(rgba * 255).astype(np.uint8)))
            return fig
        use_raster = raster if raster is not None else n > RASTER_THRESHOLD
        ordered_raster = bool(use_raster) and bool(order)
        size = pt_size if pt_size is not None else auto_point_size(n, use_raster)
        stroke = stroke_size if stroke_size is not None else profile.dimplot_stroke()
        idx = np.argsort(rank[k], kind="stable") if order else np.arange(n)
        fig, ax, node = new_plot(ax, figsize, wrapped=True)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xlabel(axis_names[0])
        ax.set_ylabel(axis_names[1])
        ax.set_title(names[k])
        colors = list(point_cols[k][idx])
        if use_raster and not ordered_raster:
            draw_raster(ax, x[idx], y[idx], colors, alpha, xlim, ylim, raster_dpi, float(size))
        else:
            draw_points(ax, x[idx], y[idx], colors, size, stroke, alpha, rasterized=ordered_raster)
        if label:
            who, px, py = ident[idx], x[idx], y[idx]
            labels = [
                ClusterLabel(float(np.median(px[who == lv])), float(np.median(py[who == lv])), lv, label_size, label_color)
                for lv in dict.fromkeys(v for v in who if v is not None)
            ]
            node.layers.append(LabelLayer(node, labels, profile, repel=stream if repel else None))
        return fig

    return several([0, 1, 2, 3], one, ncol=4, combine=combine, figsize=figsize, ax=ax, legend=False)
