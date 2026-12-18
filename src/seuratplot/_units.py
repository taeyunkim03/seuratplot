"""Unit conversions between ggplot2, grid and matplotlib.

Everything in the layout code is expressed in matplotlib points (1/72 inch).
grid's own "pt" is 1/72.27 inch, line widths are 1/96 inch and ggplot2 sizes
are millimetres, so each needs its own factor.
"""

from __future__ import annotations

# One grid point (1/72.27 in) in matplotlib points (1/72 in).
PT = 72.0 / 72.27
# ggplot2's .pt and .stroke constants.
GG_PT = 72.27 / 25.4
GG_STROKE = 96.0 / 25.4
# One R line width unit (1/96 in) in matplotlib points.
LWD = 72.0 / 96.0
# R draws pch 19 to 21 as a circle whose radius is this share of the font size.
_CIRCLE_RADIUS = 0.375


def line_width(linewidth: float) -> float:
    """Convert a ggplot2 ``linewidth`` in mm to matplotlib points."""
    return linewidth * GG_PT * LWD


def point_fontsize(size: float, stroke: float) -> float:
    """Font size grid uses to draw a ggplot2 point of the given size and stroke."""
    return size * GG_PT + stroke * GG_STROKE / 2


def point_diameter(size: float, stroke: float) -> float:
    """Diameter of the filled part of a round ggplot2 point, in matplotlib points."""
    return 2 * _CIRCLE_RADIUS * point_fontsize(size, stroke)


def point_stroke(stroke: float) -> float:
    """Outline width of a ggplot2 point in matplotlib points."""
    return stroke * GG_STROKE / 2 * LWD


def text_size(size: float) -> float:
    """Convert a ggplot2 text ``size`` in mm to a font size in points."""
    return size * GG_PT
