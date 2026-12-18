"""A layer of points turned into an image, as ggrastr does it for Seurat's violin plots.

Above 100,000 cells Seurat hands the points of a violin plot to
``ggrastr::rasterize``. ggrastr draws the layer on an off-screen Cairo device
that has the size of the plotting area and a resolution of its own, and puts
the result back as one image. The image is as large as the panel in inches
times that resolution, so it has to be built when the figure is drawn.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.path import Path
from matplotlib.transforms import Affine2D, IdentityTransform

from ._rimage import SmoothImage
from ._units import GG_STROKE, point_fontsize


def _half_up(value: float) -> int:
    return int(np.floor(value + 0.5))


_TOLERANCE = 0.1  # Cairo's default, in device pixels
_ARC_ERRORS = (
    0.0185185185185185036127,
    0.000272567143730179811158,
    2.38647043651461047433e-05,
    4.2455377443222443279e-06,
    1.11281001494389081528e-06,
    3.72662000942734705475e-07,
    1.47783685574284411325e-07,
    6.63240432022601149057e-08,
    3.2715520137536980553e-08,
    1.73863223499021216974e-08,
    9.81410988043554039085e-09,
)


def _arc_pieces(radius: float) -> int:
    """Number of curves Cairo uses for half a circle of this radius."""
    wanted = _TOLERANCE / radius
    for i, error in enumerate(_ARC_ERRORS, start=1):
        if error < wanted:
            return i
    i = len(_ARC_ERRORS) + 1
    while i < 1000:
        angle = math.pi / i
        if 2.0 / 27.0 * math.sin(angle / 4) ** 6 / math.cos(angle / 4) ** 2 <= wanted:
            break
        i += 1
    return i


def _curve_error(a, b, c, d) -> float:
    """Cairo's measure of how far a curve is from the straight line between its ends."""
    bdx, bdy, cdx, cdy = b[0] - a[0], b[1] - a[1], c[0] - a[0], c[1] - a[1]
    if a != d:
        dx, dy = d[0] - a[0], d[1] - a[1]
        v = dx * dx + dy * dy
        for which in (0, 1):
            px, py = (bdx, bdy) if which == 0 else (cdx, cdy)
            u = px * dx + py * dy
            if u >= v:
                px, py = px - dx, py - dy
            elif u > 0:
                px, py = px - u / v * dx, py - u / v * dy
            if which == 0:
                bdx, bdy = px, py
            else:
                cdx, cdy = px, py
    return max(bdx * bdx + bdy * bdy, cdx * cdx + cdy * cdy)


def _flatten(a, b, c, d, out: list) -> None:
    if _curve_error(a, b, c, d) < _TOLERANCE * _TOLERANCE:
        out.append(a)
        return
    half = lambda p, q: (p[0] + (q[0] - p[0]) / 2, p[1] + (q[1] - p[1]) / 2)  # noqa: E731
    ab, bc, cd = half(a, b), half(b, c), half(c, d)
    abbc, bccd = half(ab, bc), half(bc, cd)
    mid = half(abbc, bccd)
    _flatten(a, ab, abbc, mid, out)
    _flatten(mid, bccd, cd, d, out)


@lru_cache(maxsize=64)
def cairo_circle(radius: float) -> Path:
    """Outline of a circle as Cairo draws it, in pixels around the centre.

    Cairo builds a circle from a few curves and turns them into straight pieces that stay
    within a tenth of a pixel. Small circles therefore come out as polygons with a little
    less area than a true circle, which shows in points only a pixel or two wide.
    """
    points: list = []
    for start in (0.0, math.pi):
        pieces = _arc_pieces(radius)
        step = math.pi / pieces
        for k in range(pieces):
            t0, t1 = start + k * step, start + (k + 1) * step
            h = 4.0 / 3.0 * math.tan((t1 - t0) / 4.0)
            p0 = (radius * math.cos(t0), radius * math.sin(t0))
            p3 = (radius * math.cos(t1), radius * math.sin(t1))
            p1 = (p0[0] - h * p0[1], p0[1] + h * p0[0])
            p2 = (p3[0] + h * p3[1], p3[1] - h * p3[0])
            _flatten(p0, p1, p2, p3, points)
    points.append(points[0])
    codes = [Path.MOVETO] + [Path.LINETO] * (len(points) - 2) + [Path.CLOSEPOLY]
    return Path(np.array(points), codes)


def point_bitmap(u, v, width: float, height: float, dpi: float, size: float, stroke: float, rgba) -> np.ndarray:
    """Draw round points into an image the way R's Cairo device does.

    ``u`` and ``v`` are panel coordinates from 0 to 1, ``width`` and ``height`` the panel
    size in inches. The device fills a circle half a pixel wider than R asks for and
    then strokes its outline, both in the colour of the point.
    """
    cols, rows = max(_half_up(width * dpi), 1), max(_half_up(height * dpi), 1)
    renderer = RendererAgg(cols, rows, 72.0)
    radius = 0.375 * point_fontsize(size, stroke) * dpi / 72.0 + 0.5
    outline = stroke * GG_STROKE / 2 * dpi / 72.0
    u, v = np.asarray(u, dtype=float), np.asarray(v, dtype=float)
    keep = np.isfinite(u) & np.isfinite(v)
    offsets = np.column_stack([u[keep] * cols, v[keep] * rows])
    if len(offsets):
        gc = renderer.new_gc()
        gc.set_snap(False)
        gc.set_joinstyle("round")
        color = np.asarray(rgba, dtype=float).reshape(1, 4)
        renderer.draw_path_collection(
            gc,
            IdentityTransform(),
            [cairo_circle(round(radius, 6))],
            np.array([Affine2D().get_matrix()]),
            offsets,
            IdentityTransform(),
            color,
            color,
            [outline],
            [(0, None)],
            [True],
            [None],
            "screen",
        )
        gc.restore()
    image = np.asarray(renderer.buffer_rgba()).copy()
    image[image[..., 3] == 0] = 0  # R hands on untouched pixels as clear black
    return image


class PointImage(SmoothImage):
    """The points of one panel as an image that follows the size of the panel."""

    def __init__(self, ax, x, y, rgba, size: float, stroke: float, dpi: float, **kwargs):
        super().__init__(ax.bbox, **kwargs)
        self._panel = ax
        self._xy = (np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        self._look = (tuple(float(c) for c in rgba), float(size), float(stroke), float(dpi))
        self._built = None
        self.set_data(np.zeros((1, 1, 4), dtype=np.uint8))

    def bitmap(self) -> np.ndarray:
        """The image for the current size and limits of the panel."""
        fig = self._panel.figure
        box = self._panel.get_position()
        size = fig.get_size_inches()
        width, height = box.width * size[0], box.height * size[1]
        xlim, ylim = self._panel.get_xlim(), self._panel.get_ylim()
        key = (round(width, 9), round(height, 9), xlim, ylim)
        if self._built is None or self._built[0] != key:
            rgba, point, stroke, dpi = self._look
            u = (self._xy[0] - xlim[0]) / (xlim[1] - xlim[0])
            v = (self._xy[1] - ylim[0]) / (ylim[1] - ylim[0])
            self._built = (key, point_bitmap(u, v, width, height, dpi, point, stroke, rgba))
        return self._built[1]

    def draw(self, renderer):
        self.set_data(self.bitmap())
        super().draw(renderer)
