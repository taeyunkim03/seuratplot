"""Expression heatmap, the counterpart of Seurat's ``DoHeatmap``."""

from __future__ import annotations

import math
import warnings
from collections.abc import Sequence

import numpy as np
from matplotlib import colors as mcolors
from matplotlib import ticker as mticker
from scipy import sparse

from . import _data, _fonts
from ._color import gradient_colors, hue_pal, to_hex
from ._guides import Colorbar, Key, Legend, order_guides
from ._patchwork import several
from ._profile import get_profile
from ._scatter import new_plot
from ._theme import HEATMAP
from ._units import text_size


def purple_and_yellow(k: int = 50) -> list[str]:
    """Seurat's ``PurpleAndYellow`` palette, magenta through black to yellow."""
    half = round(k / 2)
    down, up = np.linspace(1.0, 0.0, half), np.linspace(0.0, 1.0, half)
    zero = np.zeros(half)
    red = np.concatenate([down, up])
    green = np.concatenate([zero, up])
    blue = np.concatenate([down, zero])
    return ["#" + "".join(f"{int(255 * v + 0.5):02X}" for v in rgb) for rgb in zip(red, green, blue, strict=True)]


def _sequential_sum(values: np.ndarray) -> float:
    """Sum added one value at a time, which is how Seurat's scaling adds them."""
    return float(np.cumsum(values)[-1]) if len(values) else 0.0


def scale_rows(matrix, index: Sequence[int], scale_max: float = 10.0, by_sum_of_squares: bool | None = None) -> np.ndarray:
    """Centre and scale genes across all cells like Seurat's ``ScaleData``.

    ``matrix`` is cells by genes. Returns cells by ``len(index)``. Each gene has its
    mean removed, is divided by its standard deviation and capped at ``scale_max``.
    The order of the arithmetic follows the Seurat version of the active profile, so
    the result is the same down to the last bit.
    """
    if by_sum_of_squares is None:
        by_sum_of_squares = get_profile().scale_by_sum_of_squares
    n = matrix.shape[0]
    out = np.empty((n, len(index)), dtype=float)
    columns = matrix.tocsc() if sparse.issparse(matrix) else None
    for k, j in enumerate(index):
        if columns is not None:
            dense = np.asarray(columns[:, [j]].todense(), dtype=float).ravel()
        else:
            dense = np.asarray(matrix[:, j], dtype=float).ravel()
        # Seurat keeps this matrix sparse, so only the values that are not zero enter its sums.
        stored = dense[dense != 0]
        total = _sequential_sum(stored)
        mean = total / n
        with np.errstate(invalid="ignore", divide="ignore"):
            if by_sum_of_squares:
                numerator = _sequential_sum(stored * stored) - total * total / n
                sd = math.sqrt(numerator / (n - 1)) if n > 1 and numerator >= 0 else float("nan")
                scaled = (dense - mean) * (1.0 / sd) if sd > 0 else np.zeros(n)
            else:
                squares = _sequential_sum((stored - mean) ** 2) + mean**2 * (n - len(stored))
                sd = math.sqrt(squares / (n - 1)) if n > 1 else float("nan")
                scaled = (dense - mean) / sd
        scaled[np.isnan(scaled)] = 0.0
        out[:, k] = np.minimum(scaled, scale_max)
    return out


def _group_colors(levels: list[str], group_colors) -> list[str]:
    """Colours of the group bar, filled up and made distinct the way Seurat does it."""
    default = hue_pal(len(levels))
    if group_colors is None:
        return default
    if isinstance(group_colors, dict):
        cols = [group_colors.get(lv) for lv in levels]
    else:
        given = list(group_colors)
        cols = [given[i] if i < len(given) else None for i in range(len(levels))]
    if all(c is not None for c in cols):
        return [to_hex(c) for c in cols]
    cols = [to_hex(c) if c is not None else default[i] for i, c in enumerate(cols)]
    through = len(default)

    def repeats() -> list[int]:
        seen, dup = set(), []
        for i, c in enumerate(cols):
            if c in seen:
                dup.append(i)
            seen.add(c)
        return dup

    dup = repeats()
    while dup:
        extra = hue_pal(through + len(dup))[through:]
        for i, c in zip(dup, extra, strict=True):
            cols[i] = c
        dup = repeats()
    return cols


class _HeatLayer:
    """The cells, the group bar and the group labels of a heatmap."""

    def __init__(self, node, image, n_cells, n_features, bar, bar_span, labels, label_y, size, angle, hjust):
        self.node = node
        self.image = image
        self.n_cells = n_cells
        self.n_features = n_features
        self.bar = bar
        self.bar_span = bar_span
        self.labels = labels
        self.label_y = label_y
        self.size = size
        self.angle = angle
        self.hjust = hjust
        # ggplot2 lets the bar and the labels run past the panel only when there is a bar.
        self.clip = bar is None

    def draw(self, x0: float, y0: float, w: float, h: float, painter=None) -> None:
        node = self.node
        p = painter or node.painter
        fx = node._axis_fraction(np.array([0.5, self.n_cells + 0.5]), "x")
        fy = node._axis_fraction(np.array([0.5, self.n_features + 0.5]), "y")
        left, right = x0 + fx[0] * w, x0 + fx[1] * w
        bottom, top = y0 + (1 - fy[0]) * h, y0 + (1 - fy[1]) * h
        p.cells(left, top, right - left, bottom - top, self.image)
        if self.bar is None:
            return
        by = node._axis_fraction(np.array(self.bar_span), "y")
        bar_bottom, bar_top = y0 + (1 - by[0]) * h, y0 + (1 - by[1]) * h
        p.cells(left, bar_top, right - left, bar_bottom - bar_top, self.bar)
        size = text_size(self.size)
        half = _fonts.ascent(size) / 2
        theta = math.radians(self.angle)
        ly = y0 + (1 - node._axis_fraction(np.array([self.label_y]), "y")[0]) * h
        for text, pos in self.labels:
            lx = x0 + node._axis_fraction(np.array([pos]), "x")[0] * w
            # The text is centred across its own height, whatever way it is turned.
            p.text(
                lx + half * math.sin(theta),
                ly + half * math.cos(theta),
                text,
                size,
                hjust=self.hjust,
                rotation=self.angle,
                zorder=7,
            )


def do_heatmap(
    adata,
    features=None,
    cells=None,
    group_by=None,
    group_bar: bool = True,
    group_colors=None,
    disp_min: float = -2.5,
    disp_max: float | None = None,
    slot: str = "scale.data",
    layer: str | None = None,
    use_raw: bool | None = None,
    label: bool = True,
    size: float = 5.5,
    hjust: float = 0,
    vjust: float = 0,
    angle: float = 45,
    raster: bool = True,
    draw_lines: bool = True,
    lines_width: int | None = None,
    group_bar_height: float = 0.02,
    combine: bool = True,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Heatmap of features by cell, with the cells grouped.

    Mirrors ``Seurat::DoHeatmap``.

    Parameters
    ----------
    adata
        AnnData object.
    features
        Genes to show, top to bottom. Default is the genes flagged in ``adata.var["highly_variable"]``.
    cells
        Cells to show. Default is all cells.
    group_by
        Column of ``adata.obs`` to group cells by, or several columns for one heatmap each.
        Default is the active identity.
    group_bar, group_colors, group_bar_height
        Draw a colour bar over the groups, its colours and its height as a share of the plot.
    disp_min, disp_max
        Values outside this range are drawn at its ends. ``disp_max`` defaults to 2.5 for scaled
        data and 6 otherwise.
    slot
        ``"scale.data"`` shows scaled expression and ``"data"`` shows log-normalised expression.
    layer, use_raw
        Where to read expression from. With ``slot="scale.data"`` a given ``layer`` is taken to
        hold scaled values already. Without it the log-normalised data is scaled across all cells
        the way ``Seurat::ScaleData`` does.
    label, size, hjust, vjust, angle
        Label the groups above the bar, with the text size in mm and its placement.
    raster
        Kept for compatibility. The heatmap is always drawn as an image.
    draw_lines, lines_width
        Separate groups by white lines, and their width in cells.
    combine
        With several groupings, return one figure. ``False`` returns a list.
    figsize, ax
        As in :func:`dim_plot`.

    Returns
    -------
    matplotlib.figure.Figure, or a list of figures with ``combine=False``
    """
    if slot not in ("scale.data", "data"):
        raise ValueError("slot must be 'scale.data' or 'data'")
    if group_by is not None and not isinstance(group_by, str):
        names = list(group_by)
        if len(names) > 1:

            def one(name, ax, figsize):
                return do_heatmap(
                    adata,
                    features,
                    cells=cells,
                    group_by=name,
                    group_bar=group_bar,
                    group_colors=group_colors,
                    disp_min=disp_min,
                    disp_max=disp_max,
                    slot=slot,
                    layer=layer,
                    use_raw=use_raw,
                    label=label,
                    size=size,
                    hjust=hjust,
                    vjust=vjust,
                    angle=angle,
                    raster=raster,
                    draw_lines=draw_lines,
                    lines_width=lines_width,
                    group_bar_height=group_bar_height,
                    figsize=figsize,
                    ax=ax,
                )

            return several(names, one, ncol=None, combine=combine, figsize=figsize, ax=ax)
        group_by = names[0]
    if not raster:
        warnings.warn("raster=False is not reproduced. The heatmap is drawn as an image.", stacklevel=2)
    profile = get_profile()
    if disp_max is None:
        disp_max = 2.5 if slot == "scale.data" else 6.0

    scaled_given = slot == "scale.data" and layer is not None
    matrix, var_names = _data._matrix(adata, layer, use_raw)
    if features is None:
        if "highly_variable" not in adata.var:
            raise ValueError("Pass `features`. There is no 'highly_variable' column in adata.var to fall back on.")
        features = list(adata.var_names[np.asarray(adata.var["highly_variable"], dtype=bool)])
    features = [features] if isinstance(features, str) else list(dict.fromkeys(features))
    missing = [f for f in features if f not in var_names]
    features = [f for f in features if f in var_names]
    if not features:
        raise ValueError("None of the requested features were found.")
    if missing:
        warnings.warn("The following features were omitted as they were not found: " + ", ".join(missing), stacklevel=2)
    index = [var_names.get_loc(f) for f in features]
    if slot == "scale.data" and not scaled_given:
        values = scale_rows(matrix, index)
    else:
        block = matrix[:, index]
        values = np.asarray(block.todense() if sparse.issparse(block) else block, dtype=float)

    factor, _ = _data.groups(adata, group_by)
    levels = [str(c) for c in factor.categories]
    codes = np.asarray(factor.codes)
    keep = np.flatnonzero(_data.cell_mask(adata, cells) & (codes >= 0))
    order = keep[np.argsort(codes[keep], kind="stable")]
    counts = np.bincount(codes[keep], minlength=len(levels))
    if draw_lines:
        if lines_width is None:
            lines_width = math.ceil(len(keep) * 0.0025)
        gap = int(lines_width)
    else:
        gap = 0
    shown = [k for k in range(len(levels)) if counts[k] + gap > 0]

    values = np.clip(values[order], disp_min, disp_max)
    if np.all(np.isnan(values)):
        raise ValueError("The requested features have no values in this matrix.")
    limits = (float(np.nanmin(values)), float(np.nanmax(values)))
    palette = purple_and_yellow()
    # Colours are looked up once per distinct value. Missing values are white, as in Seurat.
    distinct, inverse = np.unique(values, return_inverse=True)
    shades = [c or "#FFFFFF" for c in gradient_colors(distinct, palette, limits)]
    table = np.round(np.array([mcolors.to_rgba(c) for c in shades]) * 255).astype(np.uint8)
    cell_rgba = table[inverse.reshape(values.shape)].transpose(1, 0, 2)  # features by cells

    white = np.array([255, 255, 255, 255], dtype=np.uint8)
    n_features = len(features)
    cols = _group_colors(levels, group_colors)
    pieces, bar_pieces, label_pos = [], [], []
    start, at = 0, 0
    for k in shown:
        block = cell_rgba[:, start : start + counts[k]]
        start += counts[k]
        pieces.append(block)
        bar_pieces.append(np.tile(np.round(np.array(mcolors.to_rgba(cols[k])) * 255).astype(np.uint8), (counts[k], 1)))
        if gap:
            pieces.append(np.tile(white, (n_features, gap, 1)))
            bar_pieces.append(np.tile(white, (gap, 1)))
        width = counts[k] + gap
        # The label sits over the middle of the group, leaving out its last column when
        # lines are drawn, as Seurat does.
        last = at + width - (1 if draw_lines else 0)
        if last > at:
            label_pos.append((levels[k], (at + 1 + last) / 2))
        at += width
    image = np.concatenate(pieces, axis=1)
    n_cells = image.shape[1]

    fig, ax, node = new_plot(ax, figsize, wrapped=True, theme=HEATMAP)
    ax.set_xlim(0.4, n_cells + 0.6)
    ax.xaxis.set_major_locator(mticker.NullLocator())
    ax.yaxis.set_major_locator(mticker.FixedLocator(np.arange(1, n_features + 1)))
    ax.yaxis.set_major_formatter(mticker.FixedFormatter(features[::-1]))
    y_low, y_high = 0.4, n_features + 0.6
    bar = bar_span = None
    labels, label_y = [], 0.0
    if group_bar:
        y_range = y_high - y_low
        y_pos = y_high + y_range * 0.015
        y_max = y_pos + group_bar_height * y_range
        bar = np.concatenate(bar_pieces, axis=0)[None, :, :]
        bar_span = (y_pos, y_max)
        top = y_max
        if label:
            labels = label_pos
            label_y = y_max + y_max * 0.03 * 0.5 + vjust
            top = y_max + y_max * 0.002 * max(len(lv) for lv in levels) * size
        y_low, y_high = 0 - 0.6, top + 0.6
    ax.set_ylim(y_low, y_high)
    node.layers.append(_HeatLayer(node, image, n_cells, n_features, bar, bar_span, labels, label_y, size, angle, hjust))

    key_levels = [levels[k] for k in shown]
    key_cols = dict(zip(levels, cols, strict=True))
    if not group_bar:
        key_cols = dict(zip(key_levels, hue_pal(len(key_levels)), strict=True))
    elif not draw_lines:
        # Seurat drops the last colour here when no lines are drawn, which takes the last
        # group out of the legend.
        key_levels = [lv for lv in key_levels if lv != levels[-1]]
    keys = [Key(lv, to_hex(key_cols[lv])) for lv in key_levels]
    guides = [Colorbar(palette, limits, title="Expression"), Legend(keys, title="Identity")]
    node.guides = order_guides(guides, profile.hash_walker)
    return fig
