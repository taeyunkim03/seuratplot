"""Low level drawing in page coordinates.

The layout code works in points measured from the top left corner of the
figure, the same coordinates R's SVG output uses. The painter turns those
into matplotlib artists attached to an Axes, with clipping off, so they move
with the figure when it is resized or saved at another resolution.
"""

from __future__ import annotations

import numpy as np
from matplotlib import font_manager
from matplotlib.image import BboxImage
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path
from matplotlib.transforms import Affine2D, Bbox, TransformedBbox

from . import _fonts
from ._color import to_rgba
from ._rimage import CellImage
from ._rshape import PDF_CIRCLE_CODES, corners, pdf_circle_vertices
from ._rtext import RText

_GID = "seuratplot"


class Painter:
    """Create and track artists positioned in page points."""

    def __init__(self, ax):
        self.ax = ax
        self.artists: list = []
        self.transform = Affine2D()
        self.raster_dpi: float | None = None
        self.afm = False
        # Rectangle in page points that artists are clipped to, or None for no clipping.
        self.clip: tuple[float, float, float, float] | None = None

    def begin(self) -> None:
        """Drop the artists of the previous layout pass and refresh the transform."""
        for artist in self.artists:
            try:
                artist.remove()
            except (ValueError, NotImplementedError, AttributeError):
                pass
        self.artists = []
        fig = self.ax.figure
        scale = fig.dpi / 72.0
        self.transform = Affine2D().scale(scale, -scale).translate(0, fig.bbox.height)

    def _add(self, artist, zorder: float):
        artist.set_zorder(zorder)
        artist.set_gid(_GID)
        self.ax.add_artist(artist)
        if self.clip is None:
            artist.set_clip_on(False)
        else:
            x, y, w, h = self.clip
            artist.set_clip_box(TransformedBbox(Bbox.from_extents(x, y + h, x + w, y), self.transform))
            artist.set_clip_on(True)
        artist.set_in_layout(True)
        artist.set_snap(False)
        self.artists.append(artist)
        return artist

    def text(
        self,
        x: float,
        y: float,
        s: str,
        size: float,
        *,
        bold: bool = False,
        italic: bool = False,
        color="black",
        hjust: float = 0.0,
        rotation: float = 0.0,
        alpha: float | None = None,
        zorder: float = 6,
    ):
        """Draw text whose baseline passes through ``y``.

        ``hjust`` shifts the text along its own direction by that share of its
        width, so 0.5 centres it on the anchor and 1 ends it there.
        """
        width = _fonts.text_width(s, size, bold, italic)
        theta = np.deg2rad(rotation)
        x0 = x - hjust * width * np.cos(theta)
        y0 = y + hjust * width * np.sin(theta)
        prop = font_manager.FontProperties(fname=_fonts.font_path(bold, italic), size=size)
        artist = RText(
            x0,
            y0,
            s,
            fontproperties=prop,
            color=color,
            ha="left",
            va="baseline",
            rotation=rotation,
            rotation_mode="anchor",
            transform=self.transform,
            alpha=alpha,
            bold=bold,
            italic=italic,
        )
        return self._add(artist, zorder)

    def line(self, xs, ys, width: float, color="black", cap: str = "butt", zorder: float = 5, alpha=None):
        """Draw a polyline."""
        artist = Line2D(
            xs,
            ys,
            linewidth=width,
            color=to_rgba(color, alpha),
            solid_capstyle=cap,
            solid_joinstyle="round",
            transform=self.transform,
            antialiased=True,
        )
        return self._add(artist, zorder)

    def marker(
        self,
        x: float,
        y: float,
        diameter: float,
        stroke: float,
        color,
        *,
        fill=None,
        alpha: float | None = None,
        marker: str = "o",
        zorder: float = 6,
    ):
        """Draw one point glyph. ``diameter`` covers the filled part, as in R."""
        face = to_rgba(color if fill is None else fill, alpha)
        edge = to_rgba(color, alpha)
        # A patch is used instead of a line marker because the raster backend
        # snaps line markers to whole pixels, and R does not.
        radius = diameter / 2
        n = corners(radius * self.raster_dpi / 72.0) if self.raster_dpi else 0
        if n:
            radius = max(radius, 0.5 * 72.0 / self.raster_dpi)
            angles = 2 * np.pi * np.arange(n) / n
            verts = np.column_stack([x + radius * np.cos(angles), y + radius * np.sin(angles)])
            artist = Polygon(
                verts, closed=True, facecolor=face, edgecolor=edge, linewidth=stroke, transform=self.transform, joinstyle="round"
            )
        elif self.afm:
            path = Path(pdf_circle_vertices(x, y, radius, up=-1.0), PDF_CIRCLE_CODES)
            artist = PathPatch(
                path,
                facecolor=face,
                edgecolor=edge,
                linewidth=stroke,
                transform=self.transform,
                capstyle="round",
                joinstyle="round",
            )
        else:
            artist = Circle((x, y), radius, facecolor=face, edgecolor=edge, linewidth=stroke, transform=self.transform)
        artist.seuratplot_marker = (x, y, radius, stroke)
        return self._add(artist, zorder)

    def rect(self, x, y, w, h, *, fill=None, color=None, width: float = 0.0, radius: float = 0.0, zorder: float = 5, alpha=None):
        """Draw a rectangle given its top left corner, optionally with round corners."""
        face = to_rgba(fill, alpha) if fill is not None else "none"
        edge = to_rgba(color) if color is not None else "none"
        if radius > 0:
            artist = FancyBboxPatch(
                (x + radius, y + radius),
                w - 2 * radius,
                h - 2 * radius,
                boxstyle=f"round,pad={radius},rounding_size={radius}",
                facecolor=face,
                edgecolor=edge,
                linewidth=width,
                transform=self.transform,
                mutation_aspect=1,
            )
        else:
            artist = Rectangle(
                (x, y), w, h, facecolor=face, edgecolor=edge, linewidth=width, transform=self.transform, joinstyle="miter"
            )
        if fill is not None and color is not None:
            artist.seuratplot_box = (x, y, w, h)
        return self._add(artist, zorder)

    def cells(self, x, y, w, h, rgba: np.ndarray, *, zorder: float = 1):
        """Draw an RGBA array over a rectangle given by its top left corner, keeping its cells sharp."""
        box = TransformedBbox(Bbox.from_bounds(x, y, w, h), self.transform)
        artist = CellImage(box)
        artist.set_data(rgba)
        return self._add(artist, zorder)

    def image(self, x, y, w, h, rgba: np.ndarray, *, interpolation: str = "bilinear", zorder: float = 5):
        """Draw an RGBA array stretched over a rectangle given by its top left corner."""
        box = TransformedBbox(Bbox.from_bounds(x, y + h, w, -h), self.transform)
        artist = BboxImage(box, interpolation=interpolation, origin="lower", resample=True)
        artist.set_data(rgba)
        return self._add(artist, zorder)
