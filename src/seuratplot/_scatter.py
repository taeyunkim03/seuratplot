"""Shared pieces of the scatter based plots."""

from __future__ import annotations

import copy
import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from matplotlib import colors as mcolors
from matplotlib import pyplot as plt

from . import _fonts, _repel
from ._color import hue_pal, to_hex, to_rgba
from ._ggplot import PlotNode
from ._profile import Profile
from ._theme import COWPLOT, Theme
from ._units import GG_PT, GG_STROKE, LWD, PT, line_width, point_diameter, point_stroke, text_size

DEFAULT_FIGSIZE = (7.0, 7.0)
RASTER_THRESHOLD = 100_000

# Qualitative ColorBrewer palettes, which scale_color_brewer accepts by name.
_BREWER_QUAL = {"Accent": 8, "Dark2": 8, "Paired": 12, "Pastel1": 9, "Pastel2": 8, "Set1": 9, "Set2": 8, "Set3": 12}


def new_plot(ax=None, figsize=None, *, wrapped: bool, theme: Theme = COWPLOT):
    """Create the figure and layout node for one plot, or attach to a given Axes."""
    if ax is None:
        fig = plt.figure(figsize=figsize or DEFAULT_FIGSIZE)
        ax = fig.add_axes([0.15, 0.15, 0.7, 0.7])
        node = PlotNode(ax, theme, wrapped=wrapped, managed=True)
    else:
        fig = ax.figure
        node = PlotNode(ax, theme, wrapped=False, managed=False)
    return fig, ax, node


def auto_point_size(n: int, raster: bool = False) -> float:
    """Seurat's ``AutoPointSize``."""
    return 1.0 if raster else min(1583.0 / max(n, 1), 1.0)


def resolve_discrete_colors(levels: Sequence[str], cols, na_value: str = "grey50") -> dict[str, str | None]:
    """Assign a colour to each level the way Seurat's scale choice does.

    A level mapped to ``None`` has no colour. ggplot2 leaves such cells out of
    the plot, which happens when a ColorBrewer palette has too few colours.
    """
    n = len(levels)
    if cols is None:
        return dict(zip(levels, hue_pal(n), strict=False)) if n else {}
    if isinstance(cols, dict):
        return {lv: to_hex(cols[lv]) if lv in cols else to_hex(na_value) for lv in levels}
    if isinstance(cols, str):
        if cols in _BREWER_QUAL:
            if n > _BREWER_QUAL[cols]:
                warnings.warn(
                    f"n too large, allowed maximum for palette {cols} is {_BREWER_QUAL[cols]}. "
                    "Groups beyond that are not drawn, as in ggplot2.",
                    stacklevel=3,
                )
            cmap = plt.get_cmap(cols)
            return {lv: mcolors.to_hex(cmap(i)).upper() if i < _BREWER_QUAL[cols] else None for i, lv in enumerate(levels)}
        cols = [cols]
    cols = list(cols)
    if len(cols) < n:
        raise ValueError(f"Insufficient values in manual scale. {n} needed but only {len(cols)} provided.")
    return {lv: to_hex(c) for lv, c in zip(levels, cols, strict=False)}


def discrete_points_and_keys(values, levels, cols, na_value, key_size, stroke, key_alpha=None):
    """Colours per cell, a mask of cells that are drawn, and the legend keys."""
    from ._guides import Key
    from ._rcolors import DISCRETE_PALETTES

    present = set(v for v in values if v is not None)
    used = [lv for lv in levels if lv in present]
    if isinstance(cols, str) and cols in DISCRETE_PALETTES:
        cols = DISCRETE_PALETTES[cols][: len(used)]
    color_map = resolve_discrete_colors(used, cols, na_value)
    na_hex = to_hex(na_value)
    colors = np.array([color_map.get(v, na_hex) if v is not None else na_hex for v in values], dtype=object)
    drawn = np.array([c is not None for c in colors], dtype=bool)
    shown = [lv for lv in used if lv in cols] if isinstance(cols, dict) else used
    keys = [Key(lv, color_map[lv], size=key_size, stroke=stroke, alpha=key_alpha) for lv in shown]
    if any(v is None for v in values) and not isinstance(cols, dict):
        keys.append(Key("NA", na_hex, size=key_size, stroke=stroke, alpha=key_alpha))
    return colors, drawn, keys


def draw_points(ax, x, y, colors, size, stroke: float, alpha: float | None = 1.0, *, rasterized: bool = False, zorder: float = 1):
    """Draw ggplot2 style round points. ``size`` and ``stroke`` are ggplot2 values."""
    size = np.asarray(size, dtype=float)
    diam = point_diameter(size, stroke)
    rgba = np.array([to_rgba(c) for c in colors], dtype=float) if not isinstance(colors, np.ndarray) else colors
    if alpha is not None and alpha != 1:
        rgba = rgba.copy()
        rgba[:, 3] = rgba[:, 3] * alpha
    coll = ax.scatter(
        x,
        y,
        s=diam**2,
        c=rgba,
        marker="o",
        linewidths=point_stroke(stroke),
        edgecolors=rgba,
        zorder=zorder,
        rasterized=rasterized,
        clip_on=True,
    )
    coll.set_joinstyle("round")
    coll.set_snap(False)
    # Remembered so the shapes can follow the output resolution at draw time.
    coll.seuratplot_points = (size, stroke)
    return coll


def rasterize_points(u, v, rgba, pixels: tuple[int, int] = (512, 512), radius: float = 0.0) -> np.ndarray:
    """Bin points into a small bitmap the way Seurat's raster mode does.

    ``u`` and ``v`` are panel coordinates in [0, 1]. Each point lands in one
    pixel. Colours that share a pixel are averaged by opacity and their
    opacities combine. With a radius above one pixel the result is spread
    over a disc. Returns an array of shape (height, width, 4) with values 0 to 255.
    """
    width, height = int(pixels[0]), int(pixels[1])
    u = np.asarray(u, dtype=np.float32)
    v = np.asarray(v, dtype=np.float32)
    col = np.floor(u * np.float32(width - 1))
    row = np.floor((np.float32(1) - v) * np.float32(height - 1))
    keep = (col >= 0) & (col < width) & (row >= 0) & (row < height) & np.isfinite(col) & np.isfinite(row)
    idx = row[keep].astype(np.int64) * width + col[keep].astype(np.int64)
    rgba = np.asarray(rgba, dtype=np.float32)[keep]
    a = rgba[:, 3]
    npx = width * height
    acc = np.zeros((npx, 4), dtype=np.float64)
    for k in range(3):
        acc[:, k] = np.bincount(idx, weights=rgba[:, k] * a, minlength=npx)
    acc[:, 3] = np.bincount(idx, weights=a, minlength=npx)
    with np.errstate(divide="ignore"):
        log_t = np.bincount(idx, weights=np.log1p(-np.clip(a.astype(np.float64), 0, 1 - 1e-12)), minlength=npx)
    trans = np.exp(log_t)
    acc = acc.reshape(height, width, 4)
    trans = trans.reshape(height, width)

    if radius != 0:
        k = int(np.ceil(radius))
        offs = np.arange(-k, k + 1)
        dist = np.sqrt(offs[:, None] ** 2 + offs[None, :] ** 2)
        mask = np.clip(radius - dist, 0, 1)
        out = np.zeros_like(acc)
        out_t = np.ones_like(trans)
        pad = np.pad(acc, ((k, k), (k, k), (0, 0)))
        pad_t = np.pad(trans, ((k, k), (k, k)), constant_values=1.0)
        for i, dy in enumerate(offs):
            for j, dx in enumerate(offs):
                w = mask[i, j]
                if w <= 0:
                    continue
                out += pad[k + dy : k + dy + height, k + dx : k + dx + width] * w
                out_t *= 1 - (1 - pad_t[k + dy : k + dy + height, k + dx : k + dx + width]) * w
        acc, trans = out, out_t

    weight = np.maximum(acc[:, :, 3], 1e-9)
    img = np.zeros((height, width, 4), dtype=np.uint8)
    for k in range(3):
        img[:, :, k] = np.clip(np.floor(acc[:, :, k] / weight * 255.0), 0, 255).astype(np.uint8)
    img[:, :, 3] = np.clip(np.floor(255.0 * (1 - trans)), 0, 255).astype(np.uint8)
    return img


def draw_raster(ax, x, y, colors, alpha, xlim, ylim, pixels, pointsize):
    """Draw points as the fixed size bitmap Seurat uses above 100,000 cells."""
    u = (np.asarray(x, dtype=float) - xlim[0]) / (xlim[1] - xlim[0])
    v = (np.asarray(y, dtype=float) - ylim[0]) / (ylim[1] - ylim[0])
    rgba = np.array([to_rgba(c) for c in colors], dtype=float) if not isinstance(colors, np.ndarray) else colors.copy()
    if alpha is not None and alpha != 1:
        rgba[:, 3] = rgba[:, 3] * alpha
    img = rasterize_points(u, v, rgba, pixels, pointsize)
    return ax.imshow(
        img, extent=(xlim[0], xlim[1], ylim[0], ylim[1]), interpolation="nearest", aspect="auto", origin="upper", zorder=1
    )


@dataclass
class ClusterLabel:
    """A text label anchored to a data position inside the panel."""

    x: float
    y: float
    text: str
    size: float = 4.0
    color: str = "black"
    box_fill: str | None = None


# ggrepel measures its paddings in lines of the device's own text size, 12 points at a line height of 1.2.
_REPEL_LINE = 12.0 * 1.2


class LabelLayer:
    """Draw cluster labels like ``geom_text`` and ``geom_label``."""

    def __init__(self, node: PlotNode, labels: Sequence[ClusterLabel], profile: Profile, repel=None):
        self.node = node
        self.labels = list(labels)
        self.profile = profile
        # R's random stream as it stands when the plot is printed, and how many label
        # layers take a seed from it before this one. None leaves labels at their positions.
        self.repel = repel
        self.turn = 0
        if repel is not None:
            # Label layers take their seeds in the order they are drawn, plot after plot and
            # panel after panel, which is the order they are made in.
            figure = node.ax.figure
            made = getattr(figure, "_seuratplot_repel_layers", None)
            if made is None:
                made = figure._seuratplot_repel_layers = []
            self.turn = len(made)
            made.append(self)

    def _repelled(self, x0: float, y0: float, w: float, h: float, p) -> None:
        """Place and draw the labels the way ``geom_text_repel`` and ``geom_label_repel`` do."""
        node = self.node
        labels = self.labels
        if not labels:
            return
        at = [
            (float(node._axis_fraction(np.array([lab.x]), "x")[0]), float(node._axis_fraction(np.array([lab.y]), "y")[0]))
            for lab in labels
        ]
        boxed = labels[0].box_fill is not None
        sizes = [text_size(lab.size) for lab in labels]
        # Half the size of each label on the page. A boxed label has a quarter line of room around its text.
        room = _REPEL_LINE * 0.25 if boxed else 0.0
        half = [
            ((_fonts.text_width(lab.text, sz) / 2 + room) / w, (_fonts.ascent(sz) / 2 + room) / h)
            for lab, sz in zip(labels, sizes, strict=True)
        ]
        pad_x, pad_y = _REPEL_LINE * 0.25 / w, _REPEL_LINE * 0.25 / h
        boxes = [
            (fx - hw - pad_x, fy - hh - pad_y, fx + hw + pad_x, fy + hh + pad_y)
            for (fx, fy), (hw, hh) in zip(at, half, strict=True)
        ]
        stream = copy.deepcopy(self.repel)
        for _ in range(self.turn):
            stream.sample_int_max()
        noise = _repel.start_noise(stream, len(labels))
        point = _repel.panel_point_size(w, h, _REPEL_LINE)
        padding = _repel.panel_point_size(w, h, _REPEL_LINE * 1e-6)
        # The simulation takes a moment and gives the same answer for the same input, so the
        # last answer is kept for the next time the figure is drawn at this size.
        key = (tuple(at), tuple(boxes), point, padding, tuple(float(v) for v in noise))
        if getattr(self, "_placed", (None,))[0] != key:
            self._placed = (key, _repel.repel_boxes(at, [point] * len(labels), padding, boxes, noise))
        xs, ys, skipped = self._placed[1]

        in_cm = self.profile.repel_line_in_cm
        # Since ggrepel 0.9.7 the end of the line is worked out on the page, in centimetres.
        scale = (w / 72.0 * 2.54, h / 72.0 * 2.54) if in_cm else (1.0, 1.0)
        dot = GG_PT / GG_STROKE / 20 if in_cm else point
        reach = dot + (_REPEL_LINE * 1e-6 / 72.0 * 2.54 if in_cm else _REPEL_LINE * 1e-6 / w / 2)
        shortest = (_REPEL_LINE * 0.5 / w, _REPEL_LINE * 0.5 / h)
        for k, lab in enumerate(labels):
            if skipped[k]:
                continue
            hw, hh = half[k]
            grow_x, grow_y = (0.0, 0.0) if boxed else (pad_x / 2, pad_y / 2)
            box = (xs[k] - hw - grow_x, ys[k] - hh - grow_y, xs[k] + hw + grow_x, ys[k] + hh + grow_y)
            start = _repel.line_start(at[k], box)
            inside = box[0] <= at[k][0] <= box[2] and box[1] <= at[k][1] <= box[3]
            end = _repel.toward((start[0] * scale[0], start[1] * scale[1]), (at[k][0] * scale[0], at[k][1] * scale[1]), reach)
            end = (end[0] / scale[0], end[1] / scale[1])
            length = math.hypot(start[0] - end[0], start[1] - end[1])
            to_point = math.hypot(start[0] - at[k][0], start[1] - at[k][1])
            # The shortest line allowed is half a text line, measured along the direction of the line.
            # For text that direction runs to the end of the line, for boxed labels to the point.
            far = at[k] if boxed else end
            dx, dy = abs(start[0] - far[0]), abs(start[1] - far[1])
            d = math.hypot(dx, dy)
            limit = math.hypot(shortest[0] * dx / d, shortest[1] * dy / d) if d > 0 else 0.0
            if (
                not inside
                and d > 0
                and length > limit
                and length < to_point
                and math.hypot((start[0] - at[k][0]) * scale[0], (start[1] - at[k][1]) * scale[1]) > dot
                and to_point > math.hypot(end[0] - at[k][0], end[1] - at[k][1])
            ):
                p.line(
                    [x0 + start[0] * w, x0 + end[0] * w],
                    [y0 + (1 - start[1]) * h, y0 + (1 - end[1]) * h],
                    line_width(0.5),
                    color=lab.color,
                    zorder=7,
                )
        for k, lab in enumerate(labels):
            if skipped[k]:
                continue
            px, py = x0 + xs[k] * w, y0 + (1 - ys[k]) * h
            if boxed:
                hw, hh = half[k][0] * w, half[k][1] * h
                p.rect(
                    px - hw,
                    py - hh,
                    2 * hw,
                    2 * hh,
                    fill=lab.box_fill,
                    color=lab.color,
                    width=line_width(0.25),
                    radius=0.15 * _REPEL_LINE,
                    zorder=7.5 + k * 1e-3,
                )
            # Labels are drawn one after the other, so a later box can cover an earlier text.
            p.text(
                px, py + _fonts.ascent(sizes[k]) / 2, lab.text, sizes[k], color=lab.color, hjust=0.5, zorder=7.5 + k * 1e-3 + 5e-4
            )

    def draw(self, x0: float, y0: float, w: float, h: float, painter=None) -> None:
        node = self.node
        p = painter or node.painter
        if self.repel is not None:
            return self._repelled(x0, y0, w, h, p)
        for lab in self.labels:
            fx = node._axis_fraction(np.array([lab.x]), "x")[0]
            fy = node._axis_fraction(np.array([lab.y]), "y")[0]
            if not (-1e-9 <= fx <= 1 + 1e-9 and -1e-9 <= fy <= 1 + 1e-9):
                continue
            px, py = x0 + fx * w, y0 + (1 - fy) * h
            size = text_size(lab.size)
            asc, desc = _fonts.ascent(size), _fonts.descent(size)
            width = _fonts.text_width(lab.text, size)
            if lab.box_fill is None:
                p.text(px, py + asc / 2, lab.text, size, color=lab.color, hjust=0.5, zorder=7)
                continue
            line = size * 1.2
            pad = 0.25 * line
            top_pad = max(pad, desc)
            bottom_pad = max(pad - desc, 0.0)
            box_h = top_pad + asc + desc + bottom_pad
            box_w = width + 2 * pad
            top = py - box_h / 2
            border = self.profile.line_width(node.theme.base_size) * 0.5 if self.profile.gg4 else 0.25
            p.rect(
                px - box_w / 2,
                top,
                box_w,
                box_h,
                fill=lab.box_fill,
                color=lab.color,
                width=line_width(border),
                radius=0.15 * line,
                zorder=7,
            )
            p.text(px, top + top_pad + asc, lab.text, size, color=lab.color, hjust=0.5, zorder=8)


__all__ = [
    "DEFAULT_FIGSIZE",
    "RASTER_THRESHOLD",
    "new_plot",
    "auto_point_size",
    "resolve_discrete_colors",
    "draw_points",
    "draw_raster",
    "rasterize_points",
    "ClusterLabel",
    "LabelLayer",
    "GG_PT",
    "LWD",
    "PT",
]
