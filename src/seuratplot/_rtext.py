"""Text drawn the way R's raster devices draw it.

R's AGG based device (ragg, the default behind ``ggsave`` and RStudio's AGG
backend) places every glyph on a whole pixel, uses the font's hinting and
applies a gamma of 1.6 to the antialiasing, which makes text lighter and
crisper than matplotlib's. Text at a slant is different. There the device fills
the turned glyph outlines at their exact positions without that gamma.
``RText`` reproduces both for raster output. For PDF output it writes kerned
Helvetica the way R's ``pdf()`` device does, and for other vector formats it
falls back to ordinary matplotlib text.
"""

from __future__ import annotations

import math

import matplotlib as mpl
import numpy as np
from matplotlib import font_manager
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.path import Path
from matplotlib.text import Text
from matplotlib.transforms import Affine2D, IdentityTransform

from . import _fonts

_GAMMA = 1.6
_state = {"mode": "r", "force_metrics": None}


def set_text_rendering(mode: str = "r") -> None:
    """Choose how text is rasterised.

    Parameters
    ----------
    mode
        ``"r"`` (default) imitates R's AGG device. ``"matplotlib"`` uses
        matplotlib's own text rendering, which is slightly heavier.
    """
    if mode not in ("r", "matplotlib"):
        raise ValueError("mode must be 'r' or 'matplotlib'")
    _state["mode"] = mode


def _iround(value: float) -> int:
    return int(math.floor(value + 0.5))


class RText(Text):
    """A text artist that rasterises like R's AGG device."""

    def __init__(self, *args, bold: bool = False, italic: bool = False, **kwargs):
        super().__init__(*args, **kwargs)
        self._pt_bold = bold
        self._pt_italic = italic
        # The angle as it was asked for. R treats -90 and 270 differently, see ``_draw_r``.
        self._pt_angle = kwargs.get("rotation", 0.0) if isinstance(kwargs.get("rotation", 0.0), int | float) else 0.0

    def draw(self, renderer):
        if _state["mode"] != "r" or not self.get_visible() or not self.get_text():
            return super().draw(renderer)
        if _is_pdf(renderer) and _fonts.uses_helvetica():
            # R's pdf() device writes text in the standard Helvetica font without embedding it.
            return self._draw_core_pdf(renderer)
        if type(renderer) is not RendererAgg:
            return super().draw(renderer)
        try:
            self._draw_r(renderer)
        except Exception:  # pragma: no cover - any backend surprise falls back to plain text
            super().draw(renderer)

    def _draw_core_pdf(self, renderer) -> None:
        """Write the text in standard Helvetica, kerned pair by pair as R's pdf() device does."""
        text = self.get_text()
        size = float(math.floor(self.get_fontproperties().get_size_in_points() + 0.5))
        prop = font_manager.FontProperties(
            family="Helvetica",
            weight="bold" if self._pt_bold else "medium",
            style="italic" if self._pt_italic else "normal",
            size=size,
        )
        angle = self.get_rotation()
        theta = math.radians(angle)
        x, y = self.get_transform().transform(self.get_position())
        if renderer.flipy():
            y = renderer.get_canvas_width_height()[1] - y
        sign = -1.0 if renderer.flipy() else 1.0
        gc = renderer.new_gc()
        gc.set_foreground(self.get_color())
        gc.set_alpha(self.get_alpha())
        self._set_gc_clip(gc)
        # R writes the hyphen key as a minus sign, which the standard PDF encoding
        # lacks, so the minus is drawn as the bar it is. Curly quotes replace straight ones.
        cuts = set(_fonts.afm_kern_breaks(text, self._pt_bold, self._pt_italic))
        for i, ch in enumerate(text):
            if ch == "-":
                cuts.update((i, i + 1))
        breaks = sorted(cuts | {0, len(text)})
        scale = renderer.points_to_pixels(1.0)
        cos_t, sin_t = math.cos(theta), math.sin(theta)
        kind = _fonts.get_metrics()
        _fonts.set_metrics("afm")
        try:
            with mpl.rc_context({"pdf.use14corefonts": True}):
                for start, end in zip(breaks[:-1], breaks[1:], strict=True):
                    chunk = text[start:end]
                    if not chunk:
                        continue
                    off = 0.0
                    if start:
                        off = (
                            _fonts.text_width(text[: start + 1], size, self._pt_bold, self._pt_italic)
                            - _fonts.text_width(text[start], size, self._pt_bold, self._pt_italic)
                        ) * scale
                    ox, oy = x + off * cos_t, y + sign * off * sin_t
                    if chunk == "-":
                        x0, y0, x1, y1 = (v * size * scale for v in _fonts.afm_minus_box(self._pt_bold, self._pt_italic))
                        corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
                        verts = [(ox + cx * cos_t - cy * sin_t, oy + sign * (cx * sin_t + cy * cos_t)) for cx, cy in corners]
                        bar = Path(verts + [verts[0]], [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY])
                        gc.set_linewidth(0)
                        renderer.draw_path(gc, bar, IdentityTransform(), mpl.colors.to_rgba(self.get_color()))
                        continue
                    chunk = chunk.replace("'", "\u2019").replace("`", "\u2018")
                    renderer.draw_text(gc, ox, oy, chunk, prop, angle, False, None)
        finally:
            _fonts.set_metrics(*kind)
            gc.restore()

    def _draw_r(self, renderer) -> None:
        text = self.get_text()
        prop = self.get_fontproperties()
        size = prop.get_size_in_points()
        dpi = renderer.dpi
        px = dpi / 72.0
        angle = self.get_rotation() % 360
        theta = math.radians(angle)

        xa, ya = self.get_transform().transform(self.get_position())
        xd, yd = float(xa), float(renderer.height - ya)  # device coordinates, y down
        # R's device snaps the start of the baseline to a whole pixel in y for upright text. Its
        # test for that compares an angle in radians with degrees, which also makes it true for
        # every text turned counter-clockwise. Text turned clockwise is not snapped.
        if self._pt_angle >= 0:
            yd = float(_iround(yd))

        # A glyph starts where the text up to and including it ends, less its own advance.
        # Measuring only the text before it would miss the kerning against the previous glyph.
        offsets = [
            (
                _fonts.text_width(text[: i + 1], size, self._pt_bold, self._pt_italic)
                - _fonts.text_width(text[i], size, self._pt_bold, self._pt_italic)
            )
            * px
            if i
            else 0.0
            for i in range(len(text))
        ]
        if abs(math.fmod(angle, 90)) > 1e-6:
            return self._draw_slanted(renderer, text, offsets, xd, yd, theta, size, dpi)
        total = _fonts.text_width(text, size, self._pt_bold, self._pt_italic) * px
        pad = int(math.ceil(size * px * 1.5)) + 4
        half = int(math.ceil(total)) + pad
        width = height = 2 * half
        ox = oy = half

        # R renders glyphs at a whole pixel size while spacing them at the true size.
        pixels = _fonts.glyph_pixel_size(size, dpi)
        path = _fonts.font_path(self._pt_bold, self._pt_italic)
        base_x, base_y = _iround(xd), _iround(yd)
        if abs(math.fmod(angle, 360)) > 1e-6:
            coverage = self._turned_coverage(text, offsets, xd, yd, angle, path, pixels, width, height, ox - base_x, oy - base_y)
        else:
            # Upright text is put together from the bitmap of every glyph.
            coverage = np.zeros((height, width))
            for ch, off in zip(text, offsets, strict=False):
                glyph = None if ch == " " else _fonts.glyph_bitmap(path, pixels, ch)
                if glyph is None:
                    continue
                bitmap, left, top = glyph
                c0 = _iround(xd + off) - base_x + ox + left
                r0 = oy + top
                rr0, cc0 = max(r0, 0), max(c0, 0)
                rr1, cc1 = min(r0 + bitmap.shape[0], height), min(c0 + bitmap.shape[1], width)
                if rr1 <= rr0 or cc1 <= cc0:
                    continue
                part = bitmap[rr0 - r0 : rr1 - r0, cc0 - c0 : cc1 - c0] / 255.0
                under = coverage[rr0:rr1, cc0:cc1]
                under += part * (1.0 - under)
        rows = np.flatnonzero(coverage.max(axis=1) > 0)
        cols = np.flatnonzero(coverage.max(axis=0) > 0)
        if rows.size == 0:
            return
        r0, r1, c0, c1 = rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
        cov = coverage[r0:r1, c0:c1] ** _GAMMA
        rgba = np.array(mpl.colors.to_rgba(self.get_color()))
        alpha = self.get_alpha()
        if alpha is not None:
            rgba[3] *= alpha
        img = np.empty(cov.shape + (4,), dtype=np.uint8)
        img[:, :, :3] = np.round(rgba[:3] * 255).astype(np.uint8)
        img[:, :, 3] = np.round(cov * rgba[3] * 255).astype(np.uint8)

        # Lower left corner of the cropped bitmap in display coordinates.
        left = base_x - ox + c0
        bottom_dev = base_y - oy + r1
        gc2 = renderer.new_gc()
        gc2.set_alpha(1.0)
        if self.get_clip_on():
            gc2.set_clip_rectangle(self.clipbox)
        renderer.draw_image(gc2, left, renderer.height - bottom_dev, img[::-1])
        gc2.restore()


def _turned_coverage(self, text, offsets, xd, yd, angle, path, pixels, width, height, shift_x, shift_y) -> np.ndarray:
    """Coverage of text turned by a multiple of 90 degrees.

    Such text is filled from the turned outline of each glyph. Turning the finished
    bitmap instead would land some glyphs a pixel off.
    """
    theta = math.radians(angle)
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    tmp = RendererAgg(width, height, 72)
    gc = tmp.new_gc()
    gc.set_foreground("black")
    gc.set_antialiased(True)
    gc.set_linewidth(0)
    gc.set_snap(False)
    face = _fonts.open_face(path, shapes=True)
    face.set_size(pixels, 72)
    turn = Affine2D().rotate_deg(round(angle))
    for ch, off in zip(text, offsets, strict=False):
        if ch == " ":
            continue
        gx = _iround(xd + off * cos_t) + shift_x
        gy = _iround(yd - off * sin_t) + shift_y
        face.load_char(ord(ch), flags=_fonts._HINTED)
        verts, codes = face.get_path()
        if len(verts):
            tmp.draw_path(gc, Path(verts, codes), turn + Affine2D().translate(gx, height - gy), (0.0, 0.0, 0.0, 1.0))
    gc.restore()
    return np.asarray(tmp.buffer_rgba())[:, :, 3].astype(np.float64) / 255.0


RText._turned_coverage = _turned_coverage


def _draw_slanted(self, renderer, text, offsets, xd, yd, theta, size, dpi) -> None:
    """Text at an angle that is not a multiple of 90 degrees.

    For such text R fills the turned outline of every glyph at its exact position,
    with the font's hinting but without the gamma it applies to upright text.
    """
    face = _fonts.open_face(_fonts.font_path(self._pt_bold, self._pt_italic), shapes=True)
    face.set_size(_fonts.glyph_pixel_size(size, dpi) * 72.0 / dpi, dpi)
    turn = Affine2D().rotate(theta)
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    rgba = list(mpl.colors.to_rgba(self.get_color()))
    if self.get_alpha() is not None:
        rgba[3] *= self.get_alpha()
    gc = renderer.new_gc()
    gc.set_antialiased(True)
    gc.set_linewidth(0)
    gc.set_snap(False)
    if self.get_clip_on():
        gc.set_clip_rectangle(self.clipbox)
    for ch, off in zip(text, offsets, strict=False):
        if ch == " ":
            continue
        face.load_char(ord(ch), flags=_fonts._HINTED)
        verts, codes = face.get_path()
        if len(verts):
            place = Affine2D().translate(xd + off * cos_t, renderer.height - (yd - off * sin_t))
            renderer.draw_path(gc, Path(verts, codes), turn + place, tuple(rgba))
    gc.restore()


RText._draw_slanted = _draw_slanted


def _is_pdf(renderer) -> bool:
    inner = getattr(renderer, "_vector_renderer", renderer)
    return type(inner).__name__ == "RendererPdf"


def metrics_for(renderer, fig) -> tuple[str, float | None]:
    """Pick the text measuring mode that matches the R device for this output."""
    forced = _state.get("force_metrics")
    if forced is not None:
        return forced, (float(fig.dpi) if forced == "raster" else None)
    if _state["mode"] != "r":
        return "true", None
    if renderer is None:
        getter = getattr(fig.canvas, "get_renderer", None)
        try:
            renderer = getter() if getter is not None else None
        except Exception:  # pragma: no cover
            renderer = None
    if type(renderer) is RendererAgg:
        return "raster", float(fig.dpi)
    if _is_pdf(renderer) and _fonts.uses_helvetica():
        return "afm", None
    return "true", None


def force_metrics(kind: str | None) -> None:
    """Force a measuring mode regardless of the output. Used by the validation tools."""
    _state["force_metrics"] = kind
