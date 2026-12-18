"""Font lookup and the text measurements R's graphics engine uses.

grid measures a line of text by the ascent of the letter M, ggplot2 adds the
descent of the string "gjpqyQ", and widths are the sum of glyph advances with
pair kerning. Measuring the same way keeps every margin where R puts it.
"""

from __future__ import annotations

import math
from functools import lru_cache

import matplotlib as mpl
import numpy as np
from matplotlib import font_manager, ft2font
from matplotlib.ft2font import FT2Font

_MPL = tuple(int(p) for p in mpl.__version__.split(".")[:2])
_FREETYPE = tuple(int(p) for p in ft2font.__freetype_version__.split(".")[:2])

#: R draws glyphs with FreeType's current TrueType hinting, which leaves horizontal
#: positions alone. That arrived in FreeType 2.7. matplotlib wheels from PyPI carried
#: FreeType 2.6 until matplotlib 3.11, and with it letter shapes can only be approximated.
EXACT_HINTING = _FREETYPE >= (2, 7)

# Before matplotlib 3.11 a font face stretched glyphs eight times in x while hinting and
# divided kerning by the same factor. R does neither, so faces are opened without it.
_FACE_OPTIONS: dict = {} if _MPL >= (3, 11) else {"hinting_factor": 1}
# With the old hinting that stretch is the closest stand-in for hinting in y only, so the
# faces that glyph shapes are taken from keep it there.
_SHAPE_OPTIONS: dict = _FACE_OPTIONS if EXACT_HINTING else {"hinting_factor": 8}


def open_face(path: str, shapes: bool = False) -> FT2Font:
    """Open a font file the way R's devices use it, for measuring or for glyph shapes."""
    return FT2Font(path, **(_SHAPE_OPTIONS if shapes else _FACE_OPTIONS))


# The flag enums arrived in matplotlib 3.10. Older versions expose plain integers.
if hasattr(ft2font, "LoadFlags"):
    _NO_SCALE = ft2font.LoadFlags.NO_SCALE
    _HINTED = ft2font.LoadFlags.DEFAULT
    _KERN_UNSCALED = ft2font.Kerning.UNSCALED
else:  # pragma: no cover - exercised only on old matplotlib
    _NO_SCALE = ft2font.LOAD_NO_SCALE
    _HINTED = ft2font.LOAD_DEFAULT
    _KERN_UNSCALED = ft2font.KERNING_UNSCALED

# ggplot2's "sans" is Helvetica on macOS and Arial on Windows. The open fonts
# that follow share their metrics.
DEFAULT_FAMILY: tuple[str, ...] = ("Helvetica", "Arial", "Liberation Sans", "Nimbus Sans", "TeX Gyre Heros", "DejaVu Sans")

_state = {"family": DEFAULT_FAMILY, "custom": False}


def set_font(family: str | tuple[str, ...] | list[str] | None = None) -> None:
    """Choose the font family used for all text.

    Parameters
    ----------
    family
        A family name or a list of names tried in order. ``None`` restores the
        default chain of Helvetica, Arial and their open equivalents.
    """
    if family is None:
        _state["family"] = DEFAULT_FAMILY
    elif isinstance(family, str):
        _state["family"] = (family,) + DEFAULT_FAMILY
    else:
        _state["family"] = tuple(family)
    first = _state["family"][0].lower()
    _state["custom"] = family is not None and first not in ("helvetica", "arial", "liberation sans", "nimbus sans")
    font_path.cache_clear()


def uses_helvetica() -> bool:
    """Whether the chosen font is Helvetica or one of its metric twins."""
    return not _state["custom"]


def get_font() -> tuple[str, ...]:
    """Return the current font family chain."""
    return _state["family"]


def _face_matches(path: str, bold: bool, italic: bool) -> bool:
    """Check that a font file really is the requested face.

    Some systems keep all faces of a family in one collection file, and the
    lookup can then return the regular face for a bold request.
    """
    try:
        flags = int(open_face(path).style_flags)
    except Exception:  # pragma: no cover - unreadable font file
        return False
    return bool(flags & 2) == bold and bool(flags & 1) == italic


@lru_cache(maxsize=64)
def _find(family: tuple[str, ...], bold: bool, italic: bool) -> str:
    weight = "bold" if bold else "normal"
    style = "italic" if italic else "normal"
    first = None
    for name in family:
        prop = font_manager.FontProperties(family=name, weight=weight, style=style)
        try:
            path = font_manager.findfont(prop, fallback_to_default=False)
        except ValueError:
            continue
        if _face_matches(path, bold, italic):
            return path
        first = first or path
    return first or font_manager.findfont(font_manager.FontProperties(weight=weight, style=style))


@lru_cache(maxsize=64)
def font_path(bold: bool = False, italic: bool = False) -> str:
    """Return the font file for the current family and the given face."""
    return _find(_state["family"], bold, italic)


@lru_cache(maxsize=16)
def _face(path: str) -> FT2Font:
    return open_face(path)


@lru_cache(maxsize=16)
def _vertical_units(path: str) -> tuple[float, float]:
    font = _face(path)
    upm = font.units_per_EM
    ascent = font.load_char(ord("M"), flags=_NO_SCALE).bbox[3] / upm
    descent = max(-font.load_char(ord(ch), flags=_NO_SCALE).bbox[1] for ch in "gjpqyQ") / upm
    return ascent, max(descent, 0.0)


# Three ways of measuring text, matching R's three kinds of device.
#   "true"   the font's own outline metrics, as R's SVG device uses.
#   "raster" pixel aligned metrics. R's AGG device renders glyphs at a whole
#            number of pixels and reports their hinted bounds.
#   "afm"    Adobe's metrics for Helvetica, which R's pdf() device uses whatever
#            fonts are installed.
_metrics = {"kind": "true", "dpi": None}


def set_metrics(kind: str = "true", dpi: float | None = None) -> None:
    """Choose how text is measured. See the comment above for the three kinds."""
    _metrics["kind"] = kind
    _metrics["dpi"] = float(dpi) if dpi else None


def get_metrics() -> tuple[str, float | None]:
    """Return the current measuring mode and its resolution."""
    return _metrics["kind"], _metrics["dpi"]


# R's pdf() device uses the ISOLatin1 encoding, in which the hyphen key is the
# minus sign and the straight quotes are the curly ones.
_R_PDF_GLYPHS = {"-": "minus", "'": "quoteright", "`": "quoteleft"}


def device_size(size: float) -> float:
    """Font size the output device really uses. R's pdf() device rounds it to a whole point."""
    if _metrics["kind"] == "afm":
        return float(math.floor(size + 0.5))
    return size


class _Afm:
    """Character widths, bounding boxes and kerning pairs from an AFM file."""

    def __init__(self, path: str):
        self.width: dict[str, float] = {}
        self.bbox: dict[str, tuple[float, float, float, float]] = {}
        self.kern: dict[tuple[str, str], float] = {}
        self.name: dict[str, str] = {}
        with open(path, encoding="latin-1") as fh:
            for line in fh:
                if line.startswith("C "):
                    fields = dict(part.strip().split(" ", 1) for part in line.strip().strip(";").split(";") if part.strip())
                    code = int(fields["C"])
                    glyph = fields["N"]
                    if 32 <= code < 127:
                        self.name[chr(code)] = glyph
                    self.width[glyph] = float(fields["WX"])
                    self.bbox[glyph] = tuple(float(v) for v in fields["B"].split())
                elif line.startswith("KPX "):
                    _, first, second, value = line.split()
                    self.kern[(first, second)] = float(value)
        self.name.update(_R_PDF_GLYPHS)

    def glyph(self, ch: str) -> str:
        return self.name.get(ch, "space")

    def char_bbox(self, ch: str) -> tuple[float, float, float, float]:
        return self.bbox[self.glyph(ch)]

    def pair_kern(self, first: str, second: str) -> float:
        # R's pdf() device does not kern against a space.
        if first == " " or second == " ":
            return 0.0
        return self.kern.get((self.glyph(first), self.glyph(second)), 0.0)

    def string_width(self, text: str) -> float:
        total = 0.0
        prev = None
        for ch in text:
            total += self.width[self.glyph(ch)]
            if prev is not None:
                total += self.pair_kern(prev, ch)
            prev = ch
        return total / 1000.0


@lru_cache(maxsize=4)
def _afm(bold: bool, italic: bool) -> _Afm:
    import matplotlib as mpl

    name = "Helvetica" + ("-Bold" if bold else "") + ("Oblique" if italic and bold else "-Oblique" if italic else "")
    return _Afm(f"{mpl.get_data_path()}/fonts/pdfcorefonts/{name}.afm")


def afm_kern_breaks(text: str, bold: bool = False, italic: bool = False) -> list[int]:
    """Positions in a string where a kerning pair shifts the following text."""
    afm = _afm(bold, italic)
    return [i for i in range(1, len(text)) if afm.pair_kern(text[i - 1], text[i]) != 0.0]


def afm_minus_box(bold: bool = False, italic: bool = False) -> tuple[float, float, float, float]:
    """Outline of the minus sign in units of the font size, as (x0, y0, x1, y1)."""
    box = _afm(bold, italic).bbox["minus"]
    return tuple(v / 1000.0 for v in box)


def glyph_pixel_size(size: float, dpi: float) -> int:
    """Whole pixel size at which R's AGG device renders glyphs of a given point size."""
    return max(int(math.floor(size * dpi / 72.0 + 1e-9)), 1)


@lru_cache(maxsize=256)
def _hinted_pixels(path: str, pixels: int) -> tuple[int, int]:
    font = open_face(path, shapes=True)
    font.set_size(pixels, 72)
    top = font.load_char(ord("M"), flags=_HINTED).bbox[3] / 64.0
    low = min(font.load_char(ord(ch), flags=_HINTED).bbox[1] for ch in "gjpqyQ") / 64.0
    return int(math.ceil(top - 1e-9)), max(int(math.ceil(-low - 1e-9)), 0)


@lru_cache(maxsize=64)
def _sized_face(path: str, pixels: int) -> FT2Font:
    face = open_face(path, shapes=True)
    face.set_size(pixels, 72)
    return face


_MARGIN = 2


@lru_cache(maxsize=8192)
def glyph_bitmap(path: str, pixels: int, char: str) -> tuple[np.ndarray, int, int] | None:
    """Hinted antialiased bitmap of one character at a whole pixel size.

    Returns the coverage as an array of bytes with the column of its left edge and the
    row of its top edge, both counted from the pen position with y pointing down. This
    is the bitmap FreeType hands to R's AGG device. Characters without ink give None.
    """
    face = _sized_face(path, pixels)
    glyph = face.load_char(ord(char), flags=_HINTED)
    x0, y0, x1, y1 = (int(v) for v in glyph.bbox)
    left, top = x0 // 64, -(-y1 // 64)
    cols, rows = -(-x1 // 64) - left, top - y0 // 64
    if cols <= 0 or rows <= 0:
        return None
    width, height = cols + 2 * _MARGIN, rows + 2 * _MARGIN
    # The bitmap lands with its left edge at x plus the glyph's own left offset.
    if _MPL >= (3, 11):
        canvas = np.zeros((height, width), dtype=np.uint8)
        face.draw_glyph_to_bitmap(canvas, _MARGIN - left, _MARGIN, glyph, antialiased=True)
    else:  # pragma: no cover - old matplotlib only
        image = ft2font.FT2Image(width, height)
        face.draw_glyph_to_bitmap(image, _MARGIN - left, _MARGIN, glyph, antialiased=True)
        canvas = np.array(image, dtype=np.uint8)
    canvas.setflags(write=False)
    return canvas, left - _MARGIN, -top - _MARGIN


def _vertical(size: float, bold: bool, italic: bool) -> tuple[float, float]:
    kind, dpi = _metrics["kind"], _metrics["dpi"]
    if kind == "afm":
        size = device_size(size)
        afm = _afm(bold, italic)
        up = afm.char_bbox("M")[3] / 1000.0
        down = max(-afm.char_bbox(ch)[1] for ch in "gjpqyQ") / 1000.0
        return up * size, down * size
    path = font_path(bold, italic)
    if kind == "raster" and dpi:
        up, down = _hinted_pixels(path, glyph_pixel_size(size, dpi))
        return up * 72.0 / dpi, down * 72.0 / dpi
    a, d = _vertical_units(path)
    return a * size, d * size


def ascent(size: float, bold: bool = False, italic: bool = False) -> float:
    """Height of the letter M, which is how grid measures a line of text."""
    return _vertical(size, bold, italic)[0]


def descent(size: float, bold: bool = False, italic: bool = False) -> float:
    """Descent ggplot2 reserves below the baseline."""
    return _vertical(size, bold, italic)[1]


def text_height(size: float, bold: bool = False, italic: bool = False) -> float:
    """Ascent plus descent, the height ggplot2 gives one line of text."""
    a, d = _vertical(size, bold, italic)
    return a + d


@lru_cache(maxsize=8192)
def _width_units(path: str, text: str) -> float:
    font = _face(path)
    total = 0
    prev = None
    for ch in text:
        index = font.get_char_index(ord(ch))
        glyph = font.load_glyph(index, flags=_NO_SCALE)
        total += glyph.horiAdvance
        if prev is not None:
            total += font.get_kerning(prev, index, _KERN_UNSCALED)
        prev = index
    return total / font.units_per_EM


@lru_cache(maxsize=8192)
def _width_shaped(path: str, text: str, size_26_6: int) -> float:
    """Width in pixels the way R's text shaping reports it.

    The font size is cut to 1/64 pixel and every advance and kerning value is
    rounded to 1/64 pixel before they are added up.
    """
    font = _face(path)
    scale = size_26_6 / font.units_per_EM
    total = 0
    prev = None
    for ch in text:
        index = font.get_char_index(ord(ch))
        glyph = font.load_glyph(index, flags=_NO_SCALE)
        total += math.floor(glyph.horiAdvance * scale + 0.5)
        if prev is not None:
            kern = font.get_kerning(prev, index, _KERN_UNSCALED)
            total += int(math.copysign(math.floor(abs(kern) * scale + 0.5), kern))
        prev = index
    return total / 64.0


def text_width(text: str, size: float, bold: bool = False, italic: bool = False) -> float:
    """Advance width of a string, with kerning, in the same units as ``size``."""
    lines = str(text).split("\n")
    if _metrics["kind"] == "afm":
        return max(_afm(bold, italic).string_width(line) for line in lines) * device_size(size)
    if _metrics["kind"] == "raster" and _metrics["dpi"]:
        px = _metrics["dpi"] / 72.0
        size_26_6 = int(size * px * 64)
        return max(_width_shaped(font_path(bold, italic), line, size_26_6) for line in lines) / px
    return max(_width_units(font_path(bold, italic), line) for line in lines) * size
