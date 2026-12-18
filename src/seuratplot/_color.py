"""Colour handling that reproduces R's results value for value.

ggplot2 builds its default discrete palette with ``scales::hue_pal`` and its
continuous gradients with ``scales::colour_ramp``. Both go through the farver
package, so the conversions here follow farver's arithmetic, including its D65
white point and its rounding rule.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from matplotlib import colors as mcolors

from ._rcolors import R_COLORS

# farver derives its D65 white point from the 2 degree chromaticity coordinates.
_D65_XY = (0.31271, 0.32902)
_WX = 100 / _D65_XY[1] * _D65_XY[0]
_WY = 100.0
_WZ = 100 / _D65_XY[1] * (1 - sum(_D65_XY))
_EPS = 216.0 / 24389.0
_KAPPA = 24389.0 / 27.0


def _round_half_even(values: np.ndarray) -> np.ndarray:
    return np.rint(values)


def _xyz_to_hex(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> list[str]:
    """XYZ on a 0 to 1 scale to hex strings."""
    r = x * 3.2404542 + y * -1.5371385 + z * -0.4985314
    g = x * -0.9692660 + y * 1.8760108 + z * 0.0415560
    b = x * 0.0556434 + y * -0.2040259 + z * 1.0572252
    out = []
    for chan in (r, g, b):
        chan = np.asarray(chan, dtype=float)
        with np.errstate(invalid="ignore"):
            comp = np.where(chan > 0.0031308, 1.055 * np.power(np.abs(chan), 1 / 2.4) - 0.055, 12.92 * chan)
        out.append(np.clip(_round_half_even(comp * 255.0), 0, 255).astype(int))
    return [f"#{int(a):02X}{int(b_):02X}{int(c):02X}" for a, b_, c in zip(*out, strict=False)]


def hcl_to_hex(h: float, c: float, l: float) -> str:
    """Convert one polar LUV colour to hex the way ``farver::encode_colour`` does."""
    hr = h * math.pi / 180
    u, v = math.cos(hr) * c, math.sin(hr) * c
    if l == 0.0:
        x = y = z = 0.0
    else:
        y = ((l + 16) / 116) ** 3 if l > _EPS * _KAPPA else l / _KAPPA
        tempr = _WX + 15 * _WY + 3 * _WZ
        up, vp = 4 * _WX / tempr, 9 * _WY / tempr
        a = 1.0 / 3.0 * (52 * l / (u + 13 * l * up) - 1)
        b = -5 * y
        x = (y * (39 * l / (v + 13 * l * vp) - 5) - b) / (a + 1.0 / 3.0)
        z = x * a + b
    return _xyz_to_hex(np.array([x]), np.array([y]), np.array([z]))[0]


def hue_pal(
    n: int,
    h: tuple[float, float] = (15, 375),
    c: float = 100,
    l: float = 65,
    h_start: float = 0,
    direction: int = 1,
) -> list[str]:
    """Return ``n`` colours identical to ``scales::hue_pal()(n)`` in R.

    This is the palette ggplot2, and therefore Seurat, uses for discrete groups.
    """
    if n < 1:
        raise ValueError("Must request at least one colour from a hue palette.")
    h0, h1 = h
    if (h1 - h0) % 360 < 1:
        h1 = h1 - 360 / n
    hues = [h0] if n == 1 else [h0 + i * (h1 - h0) / (n - 1) for i in range(n)]
    pal = [hcl_to_hex((x + h_start) % 360, c, l) for x in hues]
    return pal[::-1] if direction == -1 else pal


def to_hex(color: str | Sequence[float]) -> str:
    """Resolve an R colour name, a matplotlib colour or a hex string to ``#RRGGBB``."""
    if isinstance(color, str):
        key = color.lower()
        if key in R_COLORS:
            return R_COLORS[key]
        if color.startswith("#") and len(color) in (7, 9):
            return color[:7].upper()
    return mcolors.to_hex(color).upper()


def to_rgba(color: str | Sequence[float], alpha: float | None = None) -> tuple[float, float, float, float]:
    """Resolve a colour to an RGBA tuple, reading R colour names first."""
    if isinstance(color, str) and color.startswith("#") and len(color) == 9:
        rgba = mcolors.to_rgba(color)
    else:
        rgba = mcolors.to_rgba(to_hex(color))
    if alpha is not None:
        rgba = (rgba[0], rgba[1], rgba[2], alpha)
    return rgba


def _hex_to_rgb255(colors: Sequence[str]) -> np.ndarray:
    return np.array([[int(c[i : i + 2], 16) for i in (1, 3, 5)] for c in (to_hex(c) for c in colors)], dtype=float)


def _rgb255_to_lab(rgb: np.ndarray) -> np.ndarray:
    v = rgb / 255.0
    lin = np.where(v > 0.04045, np.power((v + 0.055) / 1.055, 2.4), v / 12.92) * 100.0
    x = lin[:, 0] * 0.4124564 + lin[:, 1] * 0.3575761 + lin[:, 2] * 0.1804375
    y = lin[:, 0] * 0.2126729 + lin[:, 1] * 0.7151522 + lin[:, 2] * 0.0721750
    z = lin[:, 0] * 0.0193339 + lin[:, 1] * 0.1191920 + lin[:, 2] * 0.9503041

    def f(t: np.ndarray) -> np.ndarray:
        return np.where(t > 0.008856, np.cbrt(t), 7.787 * t + 16.0 / 116.0)

    fx, fy, fz = f(x / _WX), f(y / _WY), f(z / _WZ)
    return np.column_stack([116.0 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)])


def _lab_to_hex(lab: np.ndarray) -> list[str]:
    y = (lab[:, 0] + 16.0) / 116.0
    x = lab[:, 1] / 500.0 + y
    z = y - lab[:, 2] / 200.0

    def finv(t: np.ndarray) -> np.ndarray:
        t3 = t**3
        return np.where(t3 > 0.008856, t3, (t - 16.0 / 116.0) / 7.787)

    return _xyz_to_hex(finv(x) * _WX / 100.0, finv(y) * _WY / 100.0, finv(z) * _WZ / 100.0)


class ColourRamp:
    """Interpolate between colours in Lab space like ``scales::colour_ramp``."""

    def __init__(self, colors: Sequence[str], values: Sequence[float] | None = None):
        if len(colors) == 0:
            raise ValueError("Must provide at least one colour to create a colour ramp")
        self.colors = [to_hex(c) for c in colors]
        self._lab = _rgb255_to_lab(_hex_to_rgb255(self.colors))
        if values is None:
            self._x = np.linspace(0, 1, len(self.colors))
        else:
            self._x = np.asarray(values, dtype=float)

    def __call__(self, x: np.ndarray | Sequence[float]) -> list[str]:
        """Map values in [0, 1] to hex colours."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        if len(self.colors) == 1:
            return [self.colors[0]] * len(x)
        lab = np.column_stack([np.interp(x, self._x, self._lab[:, k]) for k in range(3)])
        return _lab_to_hex(lab)


def gradient_colors(values: np.ndarray, colors: Sequence[str], limits: tuple[float, float]) -> list[str]:
    """Colour continuous values the way a ggplot2 gradient scale does.

    Values are rescaled to [0, 1] over ``limits`` and passed through a Lab ramp.
    Values outside the limits are returned as ``None``, which ggplot2 draws with
    its ``na.value``.
    """
    values = np.asarray(values, dtype=float)
    lo, hi = limits
    if hi == lo:
        scaled = np.full(values.shape, 0.5)
    else:
        scaled = (values - lo) / (hi - lo)
    ramp = ColourRamp(colors)
    uniq, inverse = np.unique(scaled, return_inverse=True)
    ok = np.isfinite(uniq) & (uniq >= -1e-12) & (uniq <= 1 + 1e-12)
    cols = np.empty(len(uniq), dtype=object)
    cols[:] = None
    if ok.any():
        cols[ok] = ramp(np.clip(uniq[ok], 0, 1))
    return list(cols[inverse])
