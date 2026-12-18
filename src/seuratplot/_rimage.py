"""Images drawn cell by cell, the way R's raster device draws ``geom_raster``.

R scales such an image to the page without smoothing. Which source cell lands
on which pixel follows from the integer stepping its renderer uses along every
row of pixels, and the pixels on the border of the image are blended by how
much of them the image covers. Both are reproduced here, so a heatmap with more
cells than pixels shows the same cells as it does in R.
"""

from __future__ import annotations

import numpy as np
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.image import BboxImage
from matplotlib.transforms import IdentityTransform

_SUB = 256  # subpixel steps per pixel in the renderer R uses


def _iround(value: float) -> int:
    return int(value - 0.5) if value < 0 else int(value + 0.5)


def _c_divmod(a: int, b: int) -> tuple[int, int]:
    """Quotient and remainder that truncate toward zero, as in C."""
    q = abs(a) // abs(b)
    if (a < 0) != (b < 0):
        q = -q
    return q, a - q * b


def _stepped(first: int, last: int, count: int) -> np.ndarray:
    """``count`` integers from ``first`` toward ``last``, spaced by integer stepping."""
    lft, rem = _c_divmod(last - first, count)
    mod = rem
    if mod <= 0:
        mod += count
        rem += count
        lft -= 1
    mod -= count
    i = np.arange(count, dtype=np.int64)
    carried = mod + i * rem
    return first + i * lft + -((-carried) // count)


def _covered(lo: int, hi: int) -> tuple[int, np.ndarray]:
    """First pixel an interval in subpixel units touches, and how much of each pixel it covers."""
    first, last = lo >> 8, (hi - 1) >> 8
    idx = np.arange(first, last + 1, dtype=np.int64)
    cover = np.minimum(hi, (idx + 1) * _SUB) - np.maximum(lo, idx * _SUB)
    return first, cover


def resample_nearest(src: np.ndarray, left: float, top: float, width: float, height: float):
    """Scale an RGBA image onto the pixel grid without smoothing.

    ``left`` and ``top`` are the corner of the target rectangle in pixels with y
    pointing down. Returns the pixels, with partial coverage in the alpha channel,
    and the pixel position of their top left corner.
    """
    h, w = src.shape[:2]
    x_lo, x_hi = _iround(left * _SUB), _iround((left + width) * _SUB)
    y_lo, y_hi = _iround(top * _SUB), _iround((top + height) * _SUB)
    if x_hi <= x_lo or y_hi <= y_lo:
        return None, 0, 0
    px0, cover_x = _covered(x_lo, x_hi)
    py0, cover_y = _covered(y_lo, y_hi)
    alpha = np.minimum(255, (cover_y[:, None] * cover_x[None, :]) >> 8)
    out = np.zeros((len(cover_y), len(cover_x), 4), dtype=np.uint8)
    x_scale, y_scale = width / w, height / h
    memo: dict[tuple[int, int], np.ndarray] = {}
    for r in range(len(cover_y)):
        shown = np.flatnonzero(alpha[r])
        if shown.size == 0:
            continue
        start, count = int(shown[0]), int(shown[-1] - shown[0] + 1)
        cols = memo.get((start, count))
        if cols is None:
            # The renderer finds the source position of both ends of a run of pixels and
            # steps between them in whole subpixel units.
            first = _iround((px0 + start + 0.5 - left) / x_scale * _SUB)
            last = _iround((px0 + start + count + 0.5 - left) / x_scale * _SUB)
            cols = np.clip(_stepped(first, last, count) >> 8, 0, w - 1)
            memo[(start, count)] = cols
        row = min(max(_iround((py0 + r + 0.5 - top) / y_scale * _SUB) >> 8, 0), h - 1)
        out[r, start : start + count] = src[row, cols]
    out[:, :, 3] = (out[:, :, 3].astype(np.int64) * alpha // 255).astype(np.uint8)
    return out, px0, py0


def _premultiply(rgba: np.ndarray) -> np.ndarray:
    """Colour times opacity with the rounding of the renderer R uses."""
    out = rgba.astype(np.int64)
    t = out[..., :3] * out[..., 3:4] + 128
    out[..., :3] = ((t >> 8) + t) >> 8
    return out


def resample_bilinear(src: np.ndarray, left: float, top: float, width: float, height: float):
    """Scale an RGBA image onto the pixel grid with the smoothing R's raster device applies.

    Every pixel takes a weighted mix of the four source pixels around the point it maps to.
    That is all the device does, also when it shrinks an image, so a pixel never sees more
    than four source pixels. Arguments and return value are those of :func:`resample_nearest`.
    """
    h, w = src.shape[:2]
    x_lo, x_hi = _iround(left * _SUB), _iround((left + width) * _SUB)
    y_lo, y_hi = _iround(top * _SUB), _iround((top + height) * _SUB)
    if x_hi <= x_lo or y_hi <= y_lo:
        return None, 0, 0
    px0, cover_x = _covered(x_lo, x_hi)
    py0, cover_y = _covered(y_lo, y_hi)
    cover = np.minimum(255, (cover_y[:, None] * cover_x[None, :]) >> 8)
    pre = _premultiply(src)
    x_scale, y_scale = width / w, height / h
    count = len(cover_x)
    first = _iround((px0 + 0.5 - left) / x_scale * _SUB)
    last = _iround((px0 + count + 0.5 - left) / x_scale * _SUB)
    x_hr = _stepped(first, last, count) - _SUB // 2
    x_lr, fx = x_hr >> 8, (x_hr & 255)[:, None]
    xa, xb = np.clip(x_lr, 0, w - 1), np.clip(x_lr + 1, 0, w - 1)
    out = np.zeros((len(cover_y), count, 4), dtype=np.int64)
    for r in range(len(cover_y)):
        y_hr = _iround((py0 + r + 0.5 - top) / y_scale * _SUB) - _SUB // 2
        y_lr, fy = y_hr >> 8, y_hr & 255
        upper, lower = pre[min(max(y_lr, 0), h - 1)], pre[min(max(y_lr + 1, 0), h - 1)]
        mixed = (
            (_SUB * _SUB) // 2
            + upper[xa] * ((_SUB - fx) * (_SUB - fy))
            + upper[xb] * (fx * (_SUB - fy))
            + lower[xa] * ((_SUB - fx) * fy)
            + lower[xb] * (fx * fy)
        )
        out[r] = mixed >> 16
    alpha = out[..., 3:4]
    with np.errstate(divide="ignore", invalid="ignore"):
        straight = np.where(alpha > 0, np.minimum(255, (out[..., :3] * 255 + alpha // 2) // np.maximum(alpha, 1)), 0)
    result = np.concatenate([straight, alpha * cover[..., None] // 255], axis=2).astype(np.uint8)
    return result, px0, py0


class CellImage(BboxImage):
    """An image whose cells stay sharp at any size."""

    _scale_image = staticmethod(resample_nearest)

    def __init__(self, bbox, **kwargs):
        super().__init__(bbox, interpolation="none", origin="upper", resample=False, **kwargs)

    def _check_unsampled_image(self):
        # Vector output keeps the image at its own size and lets the viewer scale it, as R does.
        return True

    def make_image(self, renderer, magnification=1.0, unsampled=False):
        if type(renderer) is not RendererAgg or magnification != 1.0:
            return super().make_image(renderer, magnification, unsampled)
        box = self.get_window_extent(renderer)
        src = self.get_array()
        if src.dtype != np.uint8:
            src = np.round(np.asarray(src, dtype=float) * 255).astype(np.uint8)
        top = renderer.height - max(box.y0, box.y1)
        out, px0, py0 = self._scale_image(src, min(box.x0, box.x1), top, abs(box.width), abs(box.height))
        if out is None:
            return None, 0, 0, None
        bottom = renderer.height - (py0 + out.shape[0])
        return out[::-1], px0, bottom, IdentityTransform()


class SmoothImage(CellImage):
    """An image the device smooths when it scales it, which is how R draws a ``rasterGrob``."""

    _scale_image = staticmethod(resample_bilinear)
