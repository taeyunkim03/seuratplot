"""Legends and colour bars laid out the way ggplot2 draws them."""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from matplotlib import colors as mcolors

from . import _fonts
from ._breaks import extended_breaks, format_numbers
from ._color import ColourRamp, gradient_colors
from ._painter import Painter
from ._rhash import colourbar_hash, legend_hash
from ._rmath import seq_len_out
from ._theme import Theme
from ._units import GG_PT, LWD, PT, point_diameter, point_stroke


@dataclass
class Key:
    """One legend entry.

    ``kind`` is ``"point"`` for a point glyph or ``"rect"`` for the filled box
    ggplot2 draws for polygons such as violins. For a box ``fill`` is the
    inside, ``color`` the outline and ``linewidth`` the outline width in mm.
    """

    label: str
    color: str | None
    size: float = 1.5
    stroke: float = 0.5
    alpha: float | None = None
    fill: str | None = None
    marker: str = "o"
    kind: str = "point"
    linewidth: float = 0.5

    def glyph_size(self) -> float:
        """Room ggplot2 reserves for the glyph, which is its size in mm for a point."""
        return (self.linewidth if self.kind == "rect" else self.size) * GG_PT * PT


def _title_block(title: str | None, theme: Theme) -> tuple[float, float]:
    """Width and height a legend title takes, including the gap below it."""
    if not title:
        return 0.0, 0.0
    width = _fonts.text_width(title, theme.legend_title_size)
    height = _fonts.text_height(theme.legend_title_size) + theme.legend_key_spacing * PT
    return width, height


def _draw_title(painter: Painter, title: str | None, theme: Theme, x: float, y: float) -> None:
    if not title:
        return
    size = theme.legend_title_size
    cell = _fonts.text_height(size)
    baseline = y + cell / 2 + _fonts.ascent(size) / 2
    painter.text(x, baseline, title, size, color=theme.text_color)


@dataclass
class Legend:
    """A discrete legend with point keys."""

    keys: Sequence[Key]
    title: str | None = None
    max_rows: int = 20
    _cols: list = field(default_factory=list, repr=False)

    def _arrange(self, theme: Theme):
        n = len(self.keys)
        ncol = max(1, math.ceil(n / self.max_rows))
        nrow = math.ceil(n / ncol)
        key_min = theme.legend_key_size * PT
        label_h = _fonts.text_height(theme.legend_text_size)
        cols = []
        for c in range(ncol):
            items = list(self.keys[c * nrow : (c + 1) * nrow])
            glyph = max(k.glyph_size() for k in items) if items else 0.0
            key_w = max(key_min, glyph)
            label_w = max(_fonts.text_width(k.label, theme.legend_text_size) for k in items) if items else 0.0
            cols.append((items, key_w, label_w))
        row_h = []
        for r in range(nrow):
            glyph = max((items[r].glyph_size() for items, _, _ in cols if r < len(items)), default=0.0)
            row_h.append(max(key_min, glyph, label_h))
        return cols, row_h

    def hash(self, walker: bool = True) -> str:
        """The hash ggplot2 orders this guide by."""
        return legend_hash(self.title or "", [k.label for k in self.keys], walker)

    def measure(self, theme: Theme) -> tuple[float, float]:
        """Return the width and height of the legend in points."""
        cols, row_h = self._arrange(theme)
        gap = theme.legend_key_spacing * PT
        width = sum(key_w + gap + label_w for _, key_w, label_w in cols) + gap * (len(cols) - 1)
        title_w, title_h = _title_block(self.title, theme)
        pad = 2 * theme.legend_margin * PT
        return max(width, title_w) + pad, title_h + sum(row_h) + pad

    def draw(self, painter: Painter, theme: Theme, x: float, y: float) -> None:
        """Draw the legend with its top left corner at ``(x, y)``."""
        cols, row_h = self._arrange(theme)
        gap = theme.legend_key_spacing * PT
        x += theme.legend_margin * PT
        y += theme.legend_margin * PT
        _draw_title(painter, self.title, theme, x, y)
        _, title_h = _title_block(self.title, theme)
        size = theme.legend_text_size
        half_ascent = _fonts.ascent(size) / 2
        cx = x
        for items, key_w, label_w in cols:
            cy = y + title_h
            for r, key in enumerate(items):
                mid = cy + row_h[r] / 2
                if key.kind == "rect":
                    # The box is inset by the outline width and drawn with mitred corners.
                    lwd = min(key.linewidth, min(key_w, row_h[r]) / (GG_PT * PT) / 4)
                    inset = lwd * GG_PT * PT / 2
                    painter.rect(
                        cx + inset,
                        cy + inset,
                        key_w - 2 * inset,
                        row_h[r] - 2 * inset,
                        fill=key.fill,
                        color=key.color,
                        width=lwd * GG_PT * LWD,
                        alpha=key.alpha,
                        zorder=6,
                    )
                elif key.color is not None:
                    painter.marker(
                        cx + key_w / 2,
                        mid,
                        point_diameter(key.size, key.stroke),
                        point_stroke(key.stroke),
                        key.color,
                        fill=key.fill,
                        alpha=key.alpha,
                        marker=key.marker,
                    )
                painter.text(cx + key_w + gap, mid + half_ascent, key.label, size, color=theme.text_color)
                cy += row_h[r]
            cx += key_w + gap + label_w + gap


@dataclass
class Colorbar:
    """A continuous colour bar like ``guide_colourbar``."""

    colors: Sequence[str]
    limits: tuple[float, float]
    title: str | None = None
    breaks: Sequence[float] | None = None
    labels: Sequence[str] | None = None
    nbin: int = 300

    def _ticks(self) -> tuple[np.ndarray, list[str]]:
        lo, hi = self.limits
        if self.breaks is None:
            if hi == lo:
                breaks = np.array([lo])
            else:
                breaks = extended_breaks(lo, hi, 5)
                breaks = breaks[(breaks >= lo) & (breaks <= hi)]
        else:
            breaks = np.asarray(self.breaks, dtype=float)
        labels = list(self.labels) if self.labels is not None else format_numbers(breaks)
        return breaks, labels

    def decor(self) -> tuple[list[str], list[float]]:
        """Colours and values of the bar's slices, lowest first, as ggplot2 stores them."""
        lo, hi = self.limits
        values = seq_len_out(lo, hi, self.nbin)
        colours = gradient_colors(values, self.colors, (lo, hi))
        return ["grey50" if c is None else c for c in colours], [float(v) for v in values]

    def hash(self, walker: bool = True) -> str:
        """The hash ggplot2 orders this guide by."""
        colours, values = self.decor()
        return colourbar_hash(self.title or "", self._ticks()[1], colours, values, walker)

    def measure(self, theme: Theme) -> tuple[float, float]:
        """Return the width and height of the colour bar with its labels."""
        _, labels = self._ticks()
        key = theme.legend_key_size * PT
        gap = theme.legend_key_spacing * PT
        label_w = max((_fonts.text_width(s, theme.legend_text_size) for s in labels), default=0.0)
        title_w, title_h = _title_block(self.title, theme)
        pad = 2 * theme.legend_margin * PT
        return max(key + gap + label_w, title_w) + pad, title_h + 5 * key + pad

    def draw(self, painter: Painter, theme: Theme, x: float, y: float) -> None:
        """Draw the colour bar with its top left corner at ``(x, y)``."""
        key = theme.legend_key_size * PT
        gap = theme.legend_key_spacing * PT
        x += theme.legend_margin * PT
        y += theme.legend_margin * PT
        _draw_title(painter, self.title, theme, x, y)
        _, title_h = _title_block(self.title, theme)
        top = y + title_h
        height = 5 * key
        lo, hi = self.limits
        ramp = ColourRamp(self.colors)
        cols = ramp(np.linspace(1, 0, self.nbin)) if hi != lo else ramp(np.full(self.nbin, 0.5))
        rgba = np.array([mcolors.to_rgba(c) for c in cols]).reshape(self.nbin, 1, 4)
        painter.image(x, top, key, height, rgba)
        breaks, labels = self._ticks()
        size = theme.legend_text_size
        half_ascent = _fonts.ascent(size) / 2
        tick_len = 0.2 * key
        tick_w = 0.5 * LWD
        for value, label in zip(breaks, labels, strict=False):
            if hi == lo:
                frac = 0.5
            else:
                frac = (0.5 + (value - lo) / (hi - lo) * (self.nbin - 1)) / self.nbin
            ty = top + height * (1 - frac)
            painter.line([x, x + tick_len], [ty, ty], tick_w, "white", zorder=6)
            painter.line([x + key - tick_len, x + key], [ty, ty], tick_w, "white", zorder=6)
            painter.text(x + key + gap, ty + half_ascent, label, size, color=theme.text_color)


def order_guides(guides: Sequence, walker: bool = True) -> list:
    """Sort guides the way ggplot2 does, by the text of their hashes."""
    return sorted(guides, key=lambda guide: guide.hash(walker))
