"""Several plots on one page, arranged the way ``patchwork::wrap_plots`` arranges them.

patchwork gives every plot the same table of slots: margin, axis title, axis,
panel, legend and so on. Plots in the same column of the grid share the width of
each slot, plots in the same row share the heights, and the panels divide what
is left equally. That is what keeps the panels of a multi feature plot lined up
even when their axis labels or legends differ in size.
"""

from __future__ import annotations

import dataclasses
import math

from matplotlib.figure import Figure

from ._theme import PATCHWORK_MARGIN
from ._units import PT


def wrap_dims(n: int, nrow: int | None = None, ncol: int | None = None) -> tuple[int, int]:
    """Rows and columns for ``n`` plots, as ``patchwork::wrap_dims`` picks them."""
    if nrow is None and ncol is None:
        if n <= 3:
            return 1, n
        if n <= 6:
            return 2, (n + 1) // 2
        if n <= 12:
            return 3, (n + 2) // 3
        rows = math.ceil(math.sqrt(n))
        cols = math.ceil(n / rows)
        return cols, rows
    if ncol is None:
        return nrow, math.ceil(n / nrow)
    if nrow is None:
        return math.ceil(n / ncol), ncol
    return nrow, ncol


class Patchwork:
    """Grid of plots that share slot sizes along rows and columns."""

    def __init__(
        self, fig, nodes, *, ncol: int | None = None, nrow: int | None = None, byrow: bool = True, widths=None, heights=None
    ):
        self.fig = fig
        self.nodes = list(nodes)
        self.nrow, self.ncol = wrap_dims(len(self.nodes), nrow, ncol)
        self.byrow = byrow
        self.widths = list(widths) if widths is not None else [1.0] * self.ncol
        self.heights = list(heights) if heights is not None else [1.0] * self.nrow
        for node in self.nodes:
            node.patch = self
        fig.seuratplot_patchwork = self

    def cell(self, index: int) -> tuple[int, int]:
        if self.byrow:
            return index // self.ncol, index % self.ncol
        return index % self.nrow, index // self.nrow

    def place(self, node):
        """Panel rectangle of ``node`` in points from the top left, and its slot sizes."""
        sizes = [n.measure() for n in self.nodes]
        cells = [self.cell(i) for i in range(len(self.nodes))]
        cols = [dict(ml=0.0, ylab=0.0, axis=0.0, raxis=0.0, rlab=0.0, gap=0.0, guide=0.0, mr=0.0) for _ in range(self.ncol)]
        rows = [dict(mt=0.0, title=0.0, axis=0.0, xlab=0.0, mb=0.0) for _ in range(self.nrow)]
        for n, s, (r, c) in zip(self.nodes, sizes, cells, strict=True):
            t = n.theme
            margin = t.plot_margin * PT
            right = (t.plot_margin if t.plot_margin_right is None else t.plot_margin_right) * PT
            col, row = cols[c], rows[r]
            col["ml"] = max(col["ml"], margin)
            col["mr"] = max(col["mr"], right)
            col["ylab"] = max(col["ylab"], s.ylab_w)
            col["axis"] = max(col["axis"], s.axis_l_w)
            col["raxis"] = max(col["raxis"], s.axis_r_w)
            col["rlab"] = max(col["rlab"], s.ylab_r_w)
            col["gap"] = max(col["gap"], s.guide_gap)
            col["guide"] = max(col["guide"], s.guide_w)
            row["mt"] = max(row["mt"], margin)
            row["mb"] = max(row["mb"], margin)
            row["title"] = max(row["title"], s.title_h)
            row["axis"] = max(row["axis"], s.axis_b_h)
            row["xlab"] = max(row["xlab"], s.xlab_h)
        outer = PATCHWORK_MARGIN * PT
        width, height = self.fig.get_figwidth() * 72.0, self.fig.get_figheight() * 72.0
        free_w = max(width - 2 * outer - sum(sum(c.values()) for c in cols), 1.0)
        free_h = max(height - 2 * outer - sum(sum(r.values()) for r in rows), 1.0)
        panel_w = [free_w * w / sum(self.widths) for w in self.widths]
        panel_h = [free_h * h / sum(self.heights) for h in self.heights]

        index = next(i for i, n in enumerate(self.nodes) if n is node)
        r, c = cells[index]
        x0 = outer + sum(sum(cols[k].values()) + panel_w[k] for k in range(c))
        x0 += cols[c]["ml"] + cols[c]["ylab"] + cols[c]["axis"]
        y0 = outer + sum(sum(rows[k].values()) + panel_h[k] for k in range(r))
        y0 += rows[r]["mt"] + rows[r]["title"]
        own = sizes[index]
        aligned = dataclasses.replace(
            own,
            ylab_w=cols[c]["ylab"],
            axis_l_w=cols[c]["axis"],
            title_h=rows[r]["title"],
            axis_b_h=rows[r]["axis"],
            xlab_h=rows[r]["xlab"],
            ylab_r_w=cols[c]["rlab"],
            axis_r_w=cols[c]["raxis"],
        )
        return (x0, y0 + own.strip_h, panel_w[c], panel_h[r] - own.strip_h), aligned


def page(n: int, figsize=None) -> tuple[Figure, list]:
    """A figure with ``n`` empty Axes for plots that a ``Patchwork`` will place."""
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=figsize or (7.0, 7.0))
    return fig, [fig.add_axes([0.1, 0.1, 0.8, 0.8], label=f"seuratplot{i}") for i in range(n)]


def several(names, one, *, ncol: int | None, combine: bool, figsize, ax, legend: bool = True, nrow: int | None = None):
    """Draw one plot per name and put them on a page, or return them as separate figures.

    ``one(name, ax=..., figsize=...)`` draws a single plot and returns its figure.
    """
    from ._ggplot import node_of

    if ax is not None:
        raise ValueError("Several plots cannot be drawn into one Axes. Pass one feature, or leave out 'ax'.")
    if not combine:
        return [one(name, ax=None, figsize=figsize) for name in names]
    fig, axes = page(len(names), figsize)
    nodes = []
    for name, target in zip(names, axes, strict=True):
        one(name, ax=target, figsize=None)
        node = node_of(target)
        node.show_legend = node.show_legend and legend
        nodes.append(node)
    Patchwork(fig, nodes, ncol=ncol, nrow=nrow)
    return fig
