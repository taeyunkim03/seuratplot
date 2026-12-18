"""Theme values.

Seurat draws most plots with ``cowplot::theme_cowplot()``. The numbers below
are the resolved theme elements of that theme at its default font size of 14.
Lengths are grid points (1/72.27 inch) and font sizes are points.
"""

from __future__ import annotations

from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Theme:
    """Resolved theme elements the layout needs."""

    base_size: float = 14
    # text
    title_size: float = 16
    title_bold: bool = True
    title_hjust: float = 0.0
    title_margin_bottom: float = 7
    axis_title_size: float = 14
    axis_title_margin: float = 3.5
    # Margin on the far side of an axis title and where along the axis the title sits.
    axis_title_margin_outer: float = 0
    axis_title_hjust: float = 0.5
    # Placement of titles across their own row. 1 puts the top of the text at the top of the
    # row, 0.5 centres the text.
    axis_title_vjust: float = 1.0
    title_vjust: float = 1.0
    axis_text_size: float = 12
    axis_text_margin: float = 3
    axis_text_color: str = "black"
    # Vertical placement of y axis labels on their tick. 0.5 centres them, 0 rests them on it.
    axis_text_y_vjust: float = 0.5
    # axis lines and ticks
    axis_line: bool = True
    axis_line_width: float = 0.5
    axis_line_color: str = "black"
    axis_ticks: bool = True
    axis_ticks_width: float = 0.5
    axis_ticks_length: float = 3.5
    axis_ticks_color: str = "black"
    # legend
    legend_text_size: float = 12
    legend_title_size: float = 14
    legend_key_size: float = 15.4
    legend_key_spacing: float = 7
    legend_spacing: float = 14
    legend_box_spacing: float = 14
    legend_margin: float = 0
    # plot
    plot_margin: float = 7
    plot_margin_right: float | None = None
    panel_grid: bool = False
    # facets
    strip_text_size: float = 12
    strip_text_margin: float = 3.5
    # One line of text at grid's default font size, which is what Seurat sets between panels.
    panel_spacing: float = 14.4 * 72.27 / 72
    # Wrapped panels keep the theme's own spacing and get bold strip labels from Seurat.
    wrap_spacing: float = 7
    wrap_strip_bold: bool = True
    # Tick label sizes of one axis, when they differ from ``axis_text_size``.
    axis_text_x_size: float | None = None
    axis_text_y_size: float | None = None
    right_title_margin: float = 7
    panel_grid_color: str = "grey90"
    panel_grid_width: float = 0.5
    text_color: str = "black"

    def with_(self, **changes) -> Theme:
        """Return a copy with some elements changed."""
        return replace(self, **changes)


COWPLOT = Theme()

# ``ggridges::theme_ridges()`` at its default font size of 14, which Seurat uses for RidgePlot.
# Its text sizes are 0.857 times 14 and its legend keys are one line of 12 point text tall.
RIDGES = Theme(
    title_size=14,
    title_bold=True,
    title_margin_bottom=7,
    axis_title_margin=5.999,
    axis_title_margin_outer=2.9995,
    axis_title_hjust=1.0,
    axis_title_vjust=0.5,
    title_vjust=0.5,
    axis_text_size=11.998,
    axis_text_margin=2.9995,
    axis_text_y_vjust=0.0,
    axis_line=False,
    axis_ticks_color="grey90",
    legend_text_size=11.998,
    legend_key_size=14.4 * 72.27 / 72,
    legend_margin=7,
    plot_margin_right=14,
    panel_grid=True,
)

# ggplot2's default ``theme_grey()`` at font size 11 with white backgrounds and no axis lines
# or ticks, which is what Seurat leaves of it in DoHeatmap. Legend keys are 1.2 lines tall.
HEATMAP = Theme(
    base_size=11,
    title_size=13.2,
    title_bold=False,
    title_margin_bottom=5.5,
    axis_title_size=11,
    axis_title_margin=2.75,
    axis_text_size=8.8,
    axis_text_margin=2.2,
    axis_text_color="#4D4D4D",
    axis_line=False,
    axis_ticks=False,
    axis_ticks_length=2.75,
    legend_text_size=8.8,
    legend_title_size=11,
    legend_key_size=17.28 * 72.27 / 72,
    legend_key_spacing=5.5,
    legend_spacing=11,
    legend_box_spacing=11,
    legend_margin=5.5,
    plot_margin=5.5,
)

# Margin patchwork puts around the whole figure when Seurat wraps a plot with
# ``wrap_plots``. It comes from the default theme's ``plot.margin``.
PATCHWORK_MARGIN = 5.5
