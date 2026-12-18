"""The layout of a single ggplot2 style plot.

ggplot2 arranges a plot as a table. Titles, axis text and legends take the
exact room their text needs and the panel receives whatever is left. A
``PlotNode`` reproduces that table for one matplotlib Axes. It runs at the
start of every draw, so the plot stays faithful when the figure is resized or
saved at another size.
"""

from __future__ import annotations

import functools
import math
from dataclasses import dataclass

import matplotlib as mpl
import numpy as np
from matplotlib import ticker as mticker
from matplotlib.transforms import Bbox

from . import _fonts
from ._breaks import extended_breaks, format_numbers
from ._painter import Painter
from ._profile import get_profile
from ._rshape import shape_collection
from ._rtext import metrics_for
from ._theme import COWPLOT, PATCHWORK_MARGIN, Theme
from ._units import PT, line_width


class ExtendedLocator(mticker.Locator):
    """Tick locations chosen by ggplot2's default break algorithm."""

    def __init__(self, n: int = 5):
        self.n = n

    def __call__(self):
        vmin, vmax = self.axis.get_view_interval()
        return self.tick_values(vmin, vmax)

    def tick_values(self, vmin, vmax):
        lo, hi = min(vmin, vmax), max(vmin, vmax)
        breaks = extended_breaks(lo, hi, self.n)
        tol = (hi - lo) * 1e-10
        return breaks[(breaks >= lo - tol) & (breaks <= hi + tol)]


class RFormatter(mticker.Formatter):
    """Tick labels formatted like base R's ``format``."""

    def __call__(self, x, pos=None):
        return format_numbers([x])[0]

    def format_ticks(self, values):
        return format_numbers(values) if len(values) else []


def set_discrete_axis(ax, which: str, labels, expand: float = 0.6) -> None:
    """Give an axis one tick per level, placed at 1, 2, ... like a ggplot2 discrete scale."""
    labels = [str(v) for v in labels]
    n = len(labels)
    axis = ax.xaxis if which == "x" else ax.yaxis
    axis.set_major_locator(mticker.FixedLocator(np.arange(1, n + 1)))
    axis.set_major_formatter(mticker.FixedFormatter(labels))
    if which == "x":
        ax.set_xlim(1 - expand, n + expand)
    else:
        ax.set_ylim(1 - expand, n + expand)


def expand_limits(lo: float, hi: float, mult: float = 0.05, add: float = 0.0) -> tuple[float, float]:
    """Expand a continuous range the way a ggplot2 scale does by default."""
    if hi == lo:
        return lo - 0.5, hi + 0.5
    span = hi - lo
    return lo - span * mult - add, hi + span * mult + add


@dataclass
class _Sizes:
    left: float
    right: float
    top: float
    bottom: float
    ylab_w: float
    axis_l_w: float
    title_h: float
    axis_b_h: float
    xlab_h: float
    guide_w: float
    guide_h: float
    strip_h: float = 0.0
    guide_gap: float = 0.0
    ylab_r_w: float = 0.0
    axis_r_w: float = 0.0


# R's devices draw text from unhinted outlines. Matching that keeps glyph
# widths and weights the same as in R.
_DRAW_RC = {"text.hinting": "none", "text.antialiased": True}


def _install_draw_settings(fig) -> None:
    """Make the figure render text the way R does, without touching global settings."""
    if getattr(fig, "_seuratplot_draw", False):
        return
    original = fig.draw

    @functools.wraps(original)
    def draw(renderer, *args, **kwargs):
        with mpl.rc_context(_DRAW_RC):
            return original(renderer, *args, **kwargs)

    fig.draw = draw
    fig._seuratplot_draw = True


def _strip_axes(ax) -> None:
    """Hide everything matplotlib would draw around an Axes. SeuratPlot draws those parts itself."""
    ax.patch.set_visible(False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(
        axis="both",
        which="both",
        bottom=False,
        top=False,
        left=False,
        right=False,
        labelbottom=False,
        labeltop=False,
        labelleft=False,
        labelright=False,
    )
    ax.xaxis.label.set_visible(False)
    ax.yaxis.label.set_visible(False)
    ax.title.set_visible(False)


class _PanelLocator:
    """Places one of the extra panels of a wrapped plot where its node put it."""

    def __init__(self, node, index: int):
        self.node = node
        self.index = index

    def __call__(self, ax, renderer):
        node = self.node
        kind, dpi = metrics_for(renderer, ax.figure)
        for coll in ax.collections:
            if hasattr(coll, "seuratplot_points"):
                shape_collection(coll, dpi, pdf=kind == "afm")
        if node.wrap_free != "x":
            ax.set_xlim(node.ax.get_xlim())
        if node.wrap_free != "y":
            ax.set_ylim(node.ax.get_ylim())
        x0, y0, w, h = node._wrap_rects[self.index][:4]
        fig = ax.figure
        width, height = fig.get_figwidth() * 72.0, fig.get_figheight() * 72.0
        return Bbox.from_bounds(x0 / width, 1 - (y0 + h) / height, w / width, h / height)


class PlotNode:
    """Lay out and decorate one panel like a ggplot2 plot."""

    def __init__(self, ax, theme: Theme = COWPLOT, *, wrapped: bool = False, managed: bool = True):
        self.ax = ax
        self.theme = theme
        self.wrapped = wrapped
        self.managed = managed
        self.guides: list = []
        self.show_legend = True
        self.title_hjust = 0.5
        self.painter = Painter(ax)
        self.layer_painters: list[Painter] = []
        self.panel_rect_provider = None
        # Set when the plot is one of several on a page. The patchwork then decides where the
        # panel goes and how much room the shared slots get.
        self.patch = None
        self.layers: list = []
        self.fixed_aspect: float | None = None
        self.reserve_title = False
        # Rotation of the x axis text in degrees, with the end of each label on its tick
        # when it is not zero, like ``element_text(angle = 45, hjust = 1)``.
        self.x_text_angle = 0.0
        self.data = None
        # Panels side by side that share the y axis, as (strip label, number of x levels)
        # pairs, like ``facet_grid(~group, scales = "free_x", space = "free_x")``.
        self.facets: list[tuple[str, int]] | None = None
        self.facet_reposition = None
        self._facet_spans: list[tuple[float, float]] = []
        # Panels of equal size in a grid, one per level, like ``facet_wrap``. See ``wrap_panels``.
        self.wrap_labels: list[str] | None = None
        self.wrap_ncol = 1
        self.wrap_axes: list = []
        self._wrap_rects: list[tuple] = []
        # Where the strip labels go. "top" is level text over each panel, "turned" is text read
        # downward over each panel and "right" is level text beside each panel.
        self.wrap_strip = "top"
        # Axis that every panel scales on its own, "x", "y" or None.
        self.wrap_free: str | None = None
        self.wrap_gap: float | None = None
        self.panel_border = False
        self.axis_painters: list[Painter] = []
        # Title on the right side of the panel, turned to read downward. An empty string
        # still takes its room, as it does in ggplot2.
        self.right_title: str | None = None
        self._prepare_axes()

    # ------------------------------------------------------------------ setup
    def _prepare_axes(self) -> None:
        ax = self.ax
        ax.figure.set_facecolor("white")
        _install_draw_settings(ax.figure)
        _strip_axes(ax)
        ax.xaxis.set_major_locator(ExtendedLocator())
        ax.yaxis.set_major_locator(ExtendedLocator())
        ax.xaxis.set_major_formatter(RFormatter())
        ax.yaxis.set_major_formatter(RFormatter())
        ax.set_axes_locator(self)

    def wrap_panels(
        self, labels, ncol: int, *, strip: str = "top", free: str | None = None, gap: float | None = None, border: bool = False
    ) -> list:
        """Turn the plot into a grid of panels with a strip label each. Returns one Axes per panel."""
        self.wrap_labels = [str(v) for v in labels]
        self.wrap_ncol = max(1, min(int(ncol), len(self.wrap_labels)))
        self.wrap_strip, self.wrap_free, self.wrap_gap, self.panel_border = strip, free, gap, border
        fig = self.ax.figure
        self.wrap_axes = [self.ax]
        for i in range(1, len(self.wrap_labels)):
            extra = fig.add_axes(self.ax.get_position(), label=f"{self.ax.get_label()}_panel{i}")
            _strip_axes(extra)
            extra.set_axes_locator(_PanelLocator(self, i))
            self.wrap_axes.append(extra)
        return self.wrap_axes

    def _place_wrap(self, x0: float, y0: float, w: float, h: float, strip_h: float) -> None:
        """Lay the wrapped panels out. ``y0`` is the top of the first row of panels, below its strip."""
        t = self.theme
        gap = (t.wrap_spacing if self.wrap_gap is None else self.wrap_gap) * PT
        n, ncol = len(self.wrap_labels), self.wrap_ncol
        nrow = -(-n // ncol)
        pw = (w - gap * (ncol - 1)) / ncol
        ph = (h + strip_h - nrow * strip_h - gap * (nrow - 1)) / nrow
        rects = []
        for i in range(n):
            r, c = divmod(i, ncol)
            px = x0 + c * (pw + gap)
            py = y0 + r * (strip_h + ph + gap)
            rects.append((px, py, pw, ph, i + ncol >= n, c == 0))
        self._wrap_rects = rects

    # --------------------------------------------------------------- measuring
    def _ticks(self, which: str, ax=None) -> tuple[np.ndarray, list[str]]:
        ax = ax or self.ax
        axis = ax.xaxis if which == "x" else ax.yaxis
        lo, hi = ax.get_xlim() if which == "x" else ax.get_ylim()
        locs = np.asarray(axis.get_major_locator().tick_values(min(lo, hi), max(lo, hi)), dtype=float)
        tol = abs(hi - lo) * 1e-10
        locs = locs[(locs >= min(lo, hi) - tol) & (locs <= max(lo, hi) + tol)]
        labels = list(axis.get_major_formatter().format_ticks(locs)) if len(locs) else []
        return locs, labels

    def _tick_room(self) -> float:
        """Length an axis sets aside for its ticks."""
        t = self.theme
        if t.axis_ticks or get_profile().blank_ticks_take_room:
            return t.axis_ticks_length * PT
        return 0.0

    def _visible_guides(self) -> list:
        return self.guides if self.show_legend else []

    def _outer(self) -> float:
        return (PATCHWORK_MARGIN * PT if self.wrapped else 0.0) + self.theme.plot_margin * PT

    def measure(self) -> _Sizes:
        """Return the room every fixed part of the plot needs, in points."""
        t = self.theme
        outer = self._outer()
        title = self.ax.title.get_text()
        has_title = bool(title) or self.reserve_title
        title_h = _fonts.text_height(t.title_size, t.title_bold) + t.title_margin_bottom * PT if has_title else 0.0
        has_strip = bool(self.facets) or self.wrap_labels is not None
        strip_h = _fonts.text_height(t.strip_text_size) + 2 * t.strip_text_margin * PT if has_strip else 0.0
        strip_w = 0.0
        if self.wrap_labels is not None and self.wrap_strip != "top":
            # The strip is as deep as its longest label.
            longest = max(_fonts.text_width(s, t.strip_text_size, t.wrap_strip_bold) for s in self.wrap_labels)
            depth = longest + 2 * t.strip_text_margin * PT
            strip_h, strip_w = (depth, 0.0) if self.wrap_strip == "turned" else (0.0, depth)

        size_x = t.axis_text_x_size or t.axis_text_size
        size_y = t.axis_text_y_size or t.axis_text_size
        text_h = _fonts.text_height(size_x)
        tick = self._tick_room()
        xlabels = [s for a in (self.wrap_axes if self.wrap_free == "x" else [self.ax]) for s in self._ticks("x", a)[1]]
        ylabels = [s for a in (self.wrap_axes if self.wrap_free == "y" else [self.ax]) for s in self._ticks("y", a)[1]]
        if xlabels and self.x_text_angle:
            sin_a, cos_a = abs(math.sin(math.radians(self.x_text_angle))), abs(math.cos(math.radians(self.x_text_angle)))
            asc, desc = _fonts.ascent(size_x), _fonts.descent(size_x)
            widest = max(_fonts.text_width(s, size_x) for s in xlabels)
            text_h = widest * sin_a + asc * cos_a + desc * cos_a
        axis_b_h = tick + (t.axis_text_margin * PT + text_h if xlabels else 0.0)
        ywidth = max((_fonts.text_width(s, size_y) for s in ylabels), default=0.0)
        axis_l_w = tick + (t.axis_text_margin * PT + ywidth if ylabels else 0.0)

        xlab = self.ax.xaxis.label.get_text()
        ylab = self.ax.yaxis.label.get_text()
        label_h = _fonts.text_height(t.axis_title_size) + (t.axis_title_margin + t.axis_title_margin_outer) * PT
        xlab_h = label_h if xlab else 0.0
        ylab_w = label_h if ylab else 0.0

        guides = self._visible_guides()
        guide_w = guide_h = 0.0
        if guides:
            sizes = [g.measure(t) for g in guides]
            guide_w = max(w for w, _ in sizes)
            guide_h = sum(h for _, h in sizes) + t.legend_spacing * PT * (len(sizes) - 1)
        outer_right = outer if t.plot_margin_right is None else outer - t.plot_margin * PT + t.plot_margin_right * PT
        ylab_r_w = 0.0
        axis_r_w = strip_w
        if self.right_title is not None:
            ylab_r_w = _fonts.text_height(t.axis_title_size, True) + t.right_title_margin * PT
            # The axis on that side has no ticks or labels, yet may keep the room of its ticks.
            axis_r_w = t.axis_ticks_length * PT if get_profile().blank_ticks_take_room else 0.0
        right = outer_right + axis_r_w + ylab_r_w + (t.legend_box_spacing * PT + guide_w if guides else 0.0)
        return _Sizes(
            left=outer + ylab_w + axis_l_w,
            right=right,
            top=outer + title_h + strip_h,
            bottom=outer + xlab_h + axis_b_h,
            ylab_w=ylab_w,
            axis_l_w=axis_l_w,
            title_h=title_h,
            axis_b_h=axis_b_h,
            xlab_h=xlab_h,
            guide_w=guide_w,
            guide_h=guide_h,
            strip_h=strip_h,
            guide_gap=t.legend_box_spacing * PT if guides else 0.0,
            ylab_r_w=ylab_r_w,
            axis_r_w=axis_r_w,
        )

    def _panel_rect(self, sizes: _Sizes) -> tuple[float, float, float, float]:
        fig = self.ax.figure
        width, height = fig.get_figwidth() * 72.0, fig.get_figheight() * 72.0
        if self.panel_rect_provider is not None:
            return self.panel_rect_provider(self, sizes)
        if self.managed:
            x0, y0 = sizes.left, sizes.top
            return x0, y0, max(width - sizes.left - sizes.right, 1.0), max(height - sizes.top - sizes.bottom, 1.0)
        pos = self.ax.get_position(original=True)
        return pos.x0 * width, (1 - pos.y1) * height, pos.width * width, pos.height * height

    # ----------------------------------------------------------------- drawing
    def __call__(self, ax, renderer):
        """Axes locator hook. Places the panel and redraws every decoration."""
        kind, dpi = metrics_for(renderer, ax.figure)
        _fonts.set_metrics(kind, dpi)
        for coll in ax.collections:
            if hasattr(coll, "seuratplot_points"):
                shape_collection(coll, dpi, pdf=kind == "afm")
        self.painter.raster_dpi = dpi
        self.painter.afm = kind == "afm"
        sizes = self.measure()
        if self.patch is not None:
            (x0, y0, w, h), sizes = self.patch.place(self)
        else:
            x0, y0, w, h = self._panel_rect(sizes)
        if self.facets:
            self._place_facets(x0, w)
        if self.wrap_labels is not None:
            self._place_wrap(x0, y0, w, h, sizes.strip_h)
        self.painter.begin()
        self._decorate(sizes, x0, y0, w, h)
        fig = ax.figure
        width, height = fig.get_figwidth() * 72.0, fig.get_figheight() * 72.0
        if self.wrap_labels is not None:
            x0, y0, w, h = self._wrap_rects[0][:4]
        return Bbox.from_bounds(x0 / width, 1 - (y0 + h) / height, w / width, h / height)

    def _place_facets(self, x0: float, w: float) -> None:
        """Split the panel area into facet panels whose widths follow their number of x levels.

        One Axes spans all panels. Its x axis counts in level widths from the left edge, so
        the gaps between panels are part of the axis and change with the figure size.
        """
        gap = self.theme.panel_spacing * PT
        units = [n + 0.2 for _, n in self.facets]
        unit_pt = max((w - gap * (len(units) - 1)) / sum(units), 1e-6)
        spans, ticks = [], []
        left = 0.0
        for width_units, (_, n) in zip(units, self.facets, strict=True):
            spans.append((x0 + left, width_units * unit_pt))
            ticks.append(left / unit_pt + 0.6 + np.arange(n))
            left += width_units * unit_pt + gap
        self._facet_spans = spans
        self.ax.set_xlim(0.0, w / unit_pt)
        self.ax.xaxis.set_major_locator(mticker.FixedLocator(np.concatenate(ticks)))
        if self.facet_reposition is not None:
            self.facet_reposition(ticks)

    def _axis_fraction(self, values: np.ndarray, which: str, ax=None) -> np.ndarray:
        ax = ax or self.ax
        trans = ax.transScale + ax.transLimits
        if which == "x":
            pts = np.column_stack([values, np.full(len(values), ax.get_ylim()[0])])
            return trans.transform(pts)[:, 0]
        pts = np.column_stack([np.full(len(values), ax.get_xlim()[0]), values])
        return trans.transform(pts)[:, 1]

    def _draw_axes(
        self, x0: float, y0: float, w: float, h: float, show_x: bool = True, show_y: bool = True, *, ax=None, painter=None
    ) -> None:
        """Ticks, tick labels, axis lines and grid of one panel."""
        t = self.theme
        p = painter or self.painter
        x1, y1 = x0 + w, y0 + h
        tick = self._tick_room()
        size = t.axis_text_x_size or t.axis_text_size
        asc = _fonts.ascent(size)
        if self.panel_border:
            # Half of this line lies outside the panel, where ggplot2 clips it away.
            p.clip = (x0, y0, w, h)
            p.rect(x0, y0, w, h, color=t.axis_line_color, width=line_width(t.axis_line_width), zorder=0.5)
            p.clip = None

        xlocs, xlabels = self._ticks("x", ax)
        if t.panel_grid:
            grid_w = line_width(t.panel_grid_width)
            for xp in x0 + self._axis_fraction(xlocs, "x", ax) * w if len(xlocs) else []:
                p.line([xp, xp], [y1, y0], grid_w, t.panel_grid_color, zorder=0.4)
            ylocs_grid, _ = self._ticks("y", ax)
            for yp in y1 - self._axis_fraction(ylocs_grid, "y", ax) * h if len(ylocs_grid) else []:
                p.line([x0, x1], [yp, yp], grid_w, t.panel_grid_color, zorder=0.4)
        if len(xlocs) and show_x:
            xpos = x0 + self._axis_fraction(xlocs, "x", ax) * w
            top = y1 + tick + t.axis_text_margin * PT
            angle = self.x_text_angle
            sin_a, cos_a = math.sin(math.radians(angle)), math.cos(math.radians(angle))
            for xp, label in zip(xpos, xlabels, strict=False):
                if t.axis_ticks:
                    p.line([xp, xp], [y1, y1 + tick], line_width(t.axis_ticks_width), t.axis_ticks_color)
                if not label:
                    continue
                if angle:
                    # The top right corner of the label sits under the tick.
                    p.text(xp + asc * sin_a, top + asc * cos_a, label, size, color=t.axis_text_color, hjust=1.0, rotation=angle)
                else:
                    p.text(xp, top + asc, label, size, color=t.axis_text_color, hjust=0.5)
        ylocs, ylabels = self._ticks("y", ax)
        size = t.axis_text_y_size or t.axis_text_size
        asc = _fonts.ascent(size)
        if len(ylocs) and show_y:
            ypos = y1 - self._axis_fraction(ylocs, "y", ax) * h
            right = x0 - tick - t.axis_text_margin * PT
            for yp, label in zip(ypos, ylabels, strict=False):
                if t.axis_ticks:
                    p.line([x0 - tick, x0], [yp, yp], line_width(t.axis_ticks_width), t.axis_ticks_color)
                if label:
                    p.text(right, yp + asc * t.axis_text_y_vjust, label, size, color=t.axis_text_color, hjust=1.0)
        if t.axis_line:
            lw = line_width(t.axis_line_width)
            if show_y:
                p.line([x0, x0], [y1, y0], lw, t.axis_line_color, cap="projecting")
            if show_x:
                for left, width in self._facet_spans if self.facets else [(x0, w)]:
                    p.line([left, left + width], [y1, y1], lw, t.axis_line_color, cap="projecting")

    def _strip_baseline(self, panel_top: float, bold: bool = False) -> float:
        t = self.theme
        ss = t.strip_text_size
        strip_top = panel_top - _fonts.text_height(ss) - 2 * t.strip_text_margin * PT
        return strip_top + t.strip_text_margin * PT + _fonts.ascent(ss, bold) + 0.5 * _fonts.descent(ss, bold)

    def _decorate(self, sizes: _Sizes, x0: float, y0: float, w: float, h: float) -> None:
        t = self.theme
        p = self.painter
        x1, y1 = x0 + w, y0 + h
        if self.wrap_labels is not None:
            own_axes = self.wrap_free is not None
            while own_axes and len(self.axis_painters) < len(self.wrap_axes) - 1:
                self.axis_painters.append(Painter(self.wrap_axes[len(self.axis_painters) + 1]))
            for extra in self.axis_painters:
                extra.raster_dpi, extra.afm = p.raster_dpi, p.afm
                extra.begin()
            ss, bold = t.strip_text_size, t.wrap_strip_bold
            half = _fonts.ascent(ss, bold) / 2
            for i, ((px, py, pw, ph, show_x, show_y), label) in enumerate(zip(self._wrap_rects, self.wrap_labels, strict=True)):
                if own_axes:
                    # Each panel draws its own axes above its own content, as ggplot2 does.
                    self._draw_axes(
                        px, py, pw, ph, show_x, show_y, ax=self.wrap_axes[i], painter=p if i == 0 else self.axis_painters[i - 1]
                    )
                else:
                    self._draw_axes(px, py, pw, ph, show_x, show_y)
                if self.wrap_strip == "turned":
                    p.text(
                        px + pw / 2 - half,
                        py - sizes.strip_h / 2,
                        label,
                        ss,
                        bold=bold,
                        color=t.text_color,
                        hjust=0.5,
                        rotation=-90,
                    )
                elif self.wrap_strip == "right":
                    p.text(px + pw + sizes.axis_r_w / 2, py + ph / 2 + half, label, ss, bold=bold, color=t.text_color, hjust=0.5)
                else:
                    p.text(px + pw / 2, self._strip_baseline(py, bold), label, ss, bold=bold, color=t.text_color, hjust=0.5)
        else:
            self._draw_axes(x0, y0, w, h)
        if self.facets:
            baseline = self._strip_baseline(y0)
            for (left, width), (label, _) in zip(self._facet_spans, self.facets, strict=True):
                p.text(left + width / 2, baseline, label, t.strip_text_size, color=t.text_color, hjust=0.5)

        # axis titles
        ts = t.axis_title_size
        xlab = self.ax.xaxis.label.get_text()
        hj = t.axis_title_hjust
        if xlab:
            drop = _fonts.ascent(ts) + (1 - t.axis_title_vjust) * _fonts.descent(ts)
            baseline = y1 + sizes.axis_b_h + t.axis_title_margin * PT + drop
            p.text(x0 + hj * w, baseline, xlab, ts, color=t.text_color, hjust=hj)
        ylab = self.ax.yaxis.label.get_text()
        if ylab:
            drop = _fonts.ascent(ts) + (1 - t.axis_title_vjust) * _fonts.descent(ts)
            bx = x0 - sizes.axis_l_w - sizes.ylab_w + t.axis_title_margin_outer * PT + drop
            p.text(bx, y0 + (1 - hj) * h, ylab, ts, color=t.text_color, hjust=hj, rotation=90)

        # title
        title = self.ax.title.get_text()
        if title:
            top = y0 - sizes.title_h - sizes.strip_h
            baseline = top + _fonts.ascent(t.title_size, t.title_bold)
            baseline += (1 - t.title_vjust) * _fonts.descent(t.title_size, t.title_bold)
            p.text(
                x0 + self.title_hjust * w,
                baseline,
                title,
                t.title_size,
                bold=t.title_bold,
                color=t.text_color,
                hjust=self.title_hjust,
            )

        if self.right_title:
            # Bold, turned to read downward, with its baseline on the edge of its slot.
            rs = t.axis_title_size
            p.text(x1 + sizes.axis_r_w, y0 + h / 2, self.right_title, rs, bold=True, color=t.text_color, hjust=0.5, rotation=-90)

        # Layers are clipped to their panel and belong to its Axes, so they sit above its points.
        for painter in self.layer_painters:
            painter.raster_dpi, painter.afm = p.raster_dpi, p.afm
            painter.begin()
        for layer in self.layers:
            index = getattr(layer, "panel", None)
            rect = (x0, y0, w, h)
            if index is not None and self.wrap_labels is not None:
                rect = self._wrap_rects[index][:4]
            while len(self.layer_painters) <= (index or 0):
                target = self.wrap_axes[len(self.layer_painters)] if self.wrap_axes else self.ax
                extra = Painter(target)
                extra.raster_dpi, extra.afm = p.raster_dpi, p.afm
                extra.begin()
                self.layer_painters.append(extra)
            painter = self.layer_painters[index or 0]
            painter.clip = rect if getattr(layer, "clip", True) else None
            layer.draw(*rect, painter=painter)

        # guides, stacked and centred on the panel
        guides = self._visible_guides()
        if guides:
            gx = x1 + sizes.axis_r_w + sizes.ylab_r_w + t.legend_box_spacing * PT
            gy = y0 + h / 2 - sizes.guide_h / 2
            for guide in guides:
                _, gh = guide.measure(t)
                guide.draw(p, t, gx, gy)
                gy += gh + t.legend_spacing * PT


def node_of(obj) -> PlotNode:
    """Return the layout node of an Axes, or of the first panel of a Figure."""
    axes = obj.axes if hasattr(obj, "axes") and not hasattr(obj, "get_xlim") else [obj]
    for ax in axes:
        locator = ax.get_axes_locator()
        if isinstance(locator, PlotNode):
            return locator
    raise ValueError("This figure was not made by SeuratPlot.")


def plot_data(fig):
    """Return the table of numbers behind a summary plot, like ``plot$data`` in R.

    Dot plots return the averages and percentages. Plots without such a table return ``None``.
    """
    return node_of(fig).data


def rotated_axis(fig):
    """Turn the x axis labels by 45 degrees, like adding ``RotatedAxis()`` to a Seurat plot. Returns the figure."""
    for ax in fig.axes:
        locator = ax.get_axes_locator()
        if isinstance(locator, PlotNode):
            locator.x_text_angle = 45.0
    return fig


def no_legend(fig):
    """Remove the legend, like adding ``NoLegend()`` to a Seurat plot. Returns the figure."""
    for ax in fig.axes:
        locator = ax.get_axes_locator()
        if isinstance(locator, PlotNode):
            locator.show_legend = False
    return fig
