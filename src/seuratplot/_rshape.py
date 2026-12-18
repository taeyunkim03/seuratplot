"""Point shapes as R's AGG device draws them.

R's raster device approximates a circle with a polygon whose number of corners
depends on the radius in pixels. Points under one pixel in radius become
diamonds and points under 2.5 pixels become octagons. Using the same shapes
for raster output keeps small points the same weight as in R. Vector output
keeps true circles. PDF output writes the circle as the four curves R's pdf()
device writes, because some PDF viewers draw small points a little heavier or
lighter depending on how the circle is built.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from matplotlib.markers import MarkerStyle
from matplotlib.path import Path

from ._units import point_diameter, point_stroke


def corners(radius_px: float) -> int:
    """Number of polygon corners R's AGG device uses. Zero means a smooth circle."""
    if radius_px < 1:
        return 4
    if radius_px < 2.5:
        return 8
    if radius_px < 5:
        return 16
    if radius_px < 10:
        return 32
    if radius_px < 20:
        return 64
    return 0


@lru_cache(maxsize=8)
def polygon_path(n: int) -> Path:
    """Closed regular polygon inscribed in a circle of diameter one."""
    if n == 0:
        marker = MarkerStyle("o")
        return marker.get_path().transformed(marker.get_transform())
    angles = 2 * np.pi * np.arange(n) / n
    verts = np.column_stack([np.cos(angles), np.sin(angles)]) * 0.5
    verts = np.vstack([verts, verts[:1]])
    codes = [Path.MOVETO] + [Path.LINETO] * (n - 1) + [Path.CLOSEPOLY]
    return Path(verts, codes)


PDF_CIRCLE_CODES = [Path.MOVETO] + [Path.CURVE4] * 12


def pdf_circle_vertices(x: float, y: float, r: float, up: float = 1.0) -> np.ndarray:
    """Control points of a circle as R's pdf() device writes it. ``up`` is -1 when y grows downward."""
    a = 0.55 * r
    u = up * r
    b = up * a
    return np.array(
        [
            (x - r, y),
            (x - r, y + b),
            (x - a, y + u),
            (x, y + u),
            (x + a, y + u),
            (x + r, y + b),
            (x + r, y),
            (x + r, y - b),
            (x + a, y - u),
            (x, y - u),
            (x - a, y - u),
            (x - r, y - b),
            (x - r, y),
        ]
    )


@lru_cache(maxsize=1)
def pdf_circle_path() -> Path:
    """Open four-curve circle of diameter one."""
    return Path(pdf_circle_vertices(0.0, 0.0, 0.5), PDF_CIRCLE_CODES)


def shape_collection(coll, dpi: float | None, pdf: bool = False) -> None:
    """Give a point collection the shapes R would draw on this device."""
    size, stroke = coll.seuratplot_points
    diam = np.atleast_1d(point_diameter(np.asarray(size, dtype=float), stroke))
    if not dpi:
        coll.set_paths([pdf_circle_path() if pdf else polygon_path(0)])
        coll.set_capstyle("round" if pdf else "butt")
        coll.set_joinstyle("round")
        coll.set_sizes(diam**2)
        return
    coll.set_capstyle("butt")
    radius_px = diam / 2 * dpi / 72.0
    radius_px = np.maximum(radius_px, 0.5)
    coll.set_sizes((2 * radius_px * 72.0 / dpi) ** 2)
    counts = np.array([corners(r) for r in np.unique(radius_px)])
    if len(np.unique(counts)) == 1:
        coll.set_paths([polygon_path(int(counts[0]))])
    else:
        coll.set_paths([polygon_path(corners(r)) for r in radius_px])
    coll.set_linewidths(point_stroke(stroke))
