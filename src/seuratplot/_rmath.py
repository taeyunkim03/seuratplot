"""Numeric routines ported from base R.

Seurat's summary plots go through base R functions whose results differ in
small ways from their numpy and scipy relatives. ``mean`` and ``sum`` add in
extended precision, ``density`` bins the data and smooths with a Fourier
transform, and ``cut`` widens its outer breaks. The ports below follow R's
algorithms step by step so the numbers agree, in several cases to the last
bit. That matters more than it sounds, since ggplot2 orders legends by a hash
of the scale limits.
"""

from __future__ import annotations

import math

import numpy as np

_LD = np.longdouble
# True where numpy's long double is the 80 bit type of Intel and AMD processors.
NATIVE_EXTENDED = np.finfo(np.longdouble).nmant == 63


def _vector(values) -> np.ndarray:
    return np.asarray(values, dtype=float).ravel()


def expm1(values) -> np.ndarray:
    """``expm1`` through the C library, which is what R calls."""
    x = _vector(values)
    out = np.zeros(x.shape)
    nz = np.flatnonzero(x)
    if nz.size:
        out[nz] = np.fromiter(map(math.expm1, x[nz].tolist()), dtype=float, count=nz.size)
    return out


def log1p(values) -> np.ndarray:
    """``log1p`` through the C library."""
    x = _vector(values)
    out = np.empty(x.shape)
    for i, v in enumerate(x.tolist()):
        if v != v or v < -1:
            out[i] = np.nan
        elif v == -1:
            out[i] = -np.inf
        else:
            out[i] = math.log1p(v)
    return out


# R accumulates ``sum``, ``mean`` and ``var`` in the C type long double. On Intel and AMD
# that is the 80 bit extended format with 64 significant bits, on Apple Silicon it is a plain
# double. numpy has the 80 bit type on Linux and on Intel Macs, but not on Windows or on
# Apple Silicon, so there the same additions are carried out with whole numbers. A value is
# held as ``m * 2**e`` and rounded to 64 bits, ties to even, after every step.
_BITS = 64


def _round(m: int, e: int) -> tuple[int, int]:
    a = -m if m < 0 else m
    n = a.bit_length() - _BITS
    if n <= 0:
        return m, e
    q, rest = a >> n, a & ((1 << n) - 1)
    half = 1 << (n - 1)
    if rest > half or (rest == half and q & 1):
        q += 1
    return (-q if m < 0 else q), e + n


def _exact(x: float) -> tuple[int, int]:
    num, den = x.as_integer_ratio()
    return num, 1 - den.bit_length()


def _add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    (m1, e1), (m2, e2) = a, b
    if e1 > e2:
        return _round((m1 << (e1 - e2)) + m2, e2)
    return _round(m1 + (m2 << (e2 - e1)), e1)


def _divide(a: tuple[int, int], n: int) -> tuple[int, int]:
    m, e = a
    k = _BITS + n.bit_length() + 2
    q, rest = divmod(abs(m) << k, n)
    q = (q << 1) | (1 if rest else 0)  # the last bit only records that something was cut off
    return _round(-q if m < 0 else q, e - k - 1)


def _to_float(a: tuple[int, int]) -> float:
    return math.ldexp(float(a[0]), a[1])


def _sum_wide(values: list[float]) -> tuple[int, int]:
    total = (0, 0)
    for v in values:
        total = _add(total, _exact(v))
    return total


def _mode(x: np.ndarray) -> str:
    """How the long double sums of the active profile are carried out on this machine."""
    from ._profile import get_profile

    if not get_profile().long_double:
        return "double"
    if NATIVE_EXTENDED or not np.isfinite(x).all():
        return "native"
    return "whole"


def r_sum(values) -> float:
    """R's ``sum``, which accumulates in long double from first to last."""
    x = _vector(values)
    if x.size == 0:
        return 0.0
    mode = _mode(x)
    if mode == "whole":
        return _to_float(_sum_wide(x.tolist()))
    return float(np.cumsum(x.astype(_LD if mode == "native" else float))[-1])


def r_mean(values) -> float:
    """R's ``mean``, a sum in long double followed by one refinement pass."""
    x = _vector(values)
    n = x.size
    if n == 0:
        return float("nan")
    mode = _mode(x)
    if mode == "whole":
        items = [_exact(v) for v in x.tolist()]
        total = (0, 0)
        for item in items:
            total = _add(total, item)
        s = _divide(total, n)
        minus_s = (-s[0], s[1])
        t = (0, 0)
        for item in items:
            t = _add(t, _add(item, minus_s))
        return _to_float(_add(s, _divide(t, n)))
    wide = _LD if mode == "native" else float
    xl = x.astype(wide)
    s = np.cumsum(xl)[-1] / wide(n)
    if not np.isfinite(s):
        return float(s)
    t = np.cumsum(xl - s)[-1]
    return float(s + t / wide(n))


def col_mean(values) -> float:
    """R's ``colMeans`` for one column, which skips the refinement pass of ``mean``."""
    x = _vector(values)
    if x.size == 0:
        return float("nan")
    mode = _mode(x)
    if mode == "whole":
        return _to_float(_divide(_sum_wide(x.tolist()), x.size))
    wide = _LD if mode == "native" else float
    return float(np.cumsum(x.astype(wide))[-1] / wide(x.size))


def r_var(values) -> float:
    """R's ``var`` of a vector."""
    x = _vector(values)
    n = x.size
    if n < 2:
        return float("nan")
    dev = x - r_mean(x)
    squares = dev * dev
    mode = _mode(squares)
    if mode == "whole":
        return _to_float(_divide(_sum_wide(squares.tolist()), n - 1))
    wide = _LD if mode == "native" else float
    return float(np.cumsum(squares.astype(wide))[-1] / wide(n - 1))


def r_scale(values) -> np.ndarray:
    """R's ``scale`` for one column: centre on the mean, divide by the standard deviation."""
    x = _vector(values)
    centred = x - col_mean(x)
    spread = math.sqrt(r_sum(centred * centred) / max(1, x.size - 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        return centred / spread


def quantile7(values, probs) -> np.ndarray:
    """R's default ``quantile`` (type 7)."""
    x = np.sort(_vector(values))
    n = x.size
    probs = np.atleast_1d(np.asarray(probs, dtype=float))
    index = (n - 1) * probs
    lo = np.floor(index + 4 * np.finfo(float).eps).astype(int)
    hi = np.minimum(lo + 1, n - 1)
    frac = index - lo
    frac[np.abs(frac) < 4 * np.finfo(float).eps] = 0.0
    out = x[lo].copy()
    move = frac > 0
    out[move] = (1 - frac[move]) * x[lo[move]] + frac[move] * x[hi[move]]
    return out


def bw_nrd0(values) -> float:
    """Silverman's rule of thumb as R's ``bw.nrd0`` computes it."""
    x = _vector(values)
    if x.size < 2:
        raise ValueError("need at least 2 data points")
    hi = math.sqrt(r_var(x))
    q = quantile7(x, [0.25, 0.75])
    lo = min(hi, (q[1] - q[0]) / 1.34)
    if not lo:
        lo = hi or abs(x[0]) or 1.0
    return 0.9 * lo * x.size ** (-0.2)


def _bin_dist(x: np.ndarray, weights: np.ndarray, lo: float, up: float, n: int) -> np.ndarray:
    """Linear binning used by ``density`` (R's ``BinDist``)."""
    y = np.zeros(2 * n)
    delta = (up - lo) / (n - 1)
    pos = (x - lo) / delta
    ix = np.floor(pos).astype(np.int64)
    fx = pos - ix
    inside = (ix >= 0) & (ix <= n - 2)
    np.add.at(y, ix[inside], weights[inside] * (1 - fx[inside]))
    np.add.at(y, ix[inside] + 1, weights[inside] * fx[inside])
    below = ix == -1
    y[0] += float(np.sum(weights[below] * fx[below]))
    above = ix == n - 1
    np.add.at(y, ix[above], weights[above] * (1 - fx[above]))
    return y


def seq_len_out(start: float, stop: float, n: int) -> np.ndarray:
    """R's ``seq(from, to, length.out = n)``."""
    if n == 1:
        return np.array([start])
    step = (stop - start) / (n - 1)
    out = start + np.arange(n) * step
    out[-1] = stop
    return out


def density(
    values, bw: float, start: float, stop: float, *, n: int = 512, weights=None, adjust: float = 1.0, old_coords: bool = False
):
    """Gaussian kernel density estimate as R's ``density.default`` computes it.

    Returns the ``n`` evaluation points between ``start`` and ``stop`` and the
    density at each. R 4.4.0 changed the grid of the kernel slightly.
    ``old_coords`` gives the result of earlier R versions.
    """
    x = _vector(values)
    if weights is None:
        weights = np.full(x.size, 1.0 / x.size)
    weights = np.asarray(weights, dtype=float)
    bw = bw * adjust
    n_user = n
    n = max(n, 512)
    if n > 512:
        n = 2 ** math.ceil(math.log2(n))
    lo = start - 4 * bw
    up = stop + 4 * bw
    y = _bin_dist(x, weights, lo, up, n)
    factor = 2.0 if old_coords else (2 * n - 1) / (n - 1)
    kords = seq_len_out(0.0, factor * (up - lo), 2 * n)
    kords[n + 1 :] = -kords[n - 1 : 0 : -1]
    kords = np.exp(-0.5 * (kords / bw) ** 2) / (bw * math.sqrt(2 * math.pi))
    conv = np.fft.ifft(np.fft.fft(y) * np.conj(np.fft.fft(kords)))
    smooth = np.maximum(0.0, conv.real[:n])
    grid = seq_len_out(lo, up, n)
    at = seq_len_out(start, stop, n_user)
    return at, np.interp(at, grid, smooth)


def cut_number(values, breaks: int) -> np.ndarray:
    """R's ``cut(x, breaks = k)`` as integer codes starting at one. Missing values give zero."""
    x = _vector(values)
    finite = x[np.isfinite(x)]
    codes = np.zeros(x.size, dtype=int)
    if finite.size == 0:
        return codes
    lo, hi = float(finite.min()), float(finite.max())
    span = hi - lo
    if span == 0:
        span = abs(lo) if lo != 0 else 1.0
        edges = seq_len_out(lo - span / 1000, hi + span / 1000, breaks + 1)
    else:
        edges = seq_len_out(lo, hi, breaks + 1)
        edges[0] = lo - span / 1000
        edges[-1] = hi + span / 1000
    ok = np.isfinite(x)
    found = np.searchsorted(edges, x[ok], side="left")
    found[(found < 1) | (found > breaks)] = 0
    codes[ok] = found
    return codes


def hclust_order(matrix: np.ndarray) -> np.ndarray:
    """Leaf order of ``hclust(dist(m))`` with complete linkage, as zero based row indices."""
    m = np.asarray(matrix, dtype=float)
    n = m.shape[0]
    if n < 2:
        return np.arange(n)
    usable = np.isfinite(m)
    dist = np.full((n, n), np.inf)
    for i in range(n):
        for j in range(i + 1, n):
            both = usable[i] & usable[j]
            count = int(both.sum())
            if count == 0:
                raise ValueError("NA/NaN/Inf in foreign function call (arg 10)")
            total = float(np.sum((m[i, both] - m[j, both]) ** 2))
            if count != m.shape[1]:
                total /= count / m.shape[1]
            dist[i, j] = dist[j, i] = math.sqrt(total)
    active = list(range(n))
    label = {i: -(i + 1) for i in range(n)}
    merges: list[tuple[int, int]] = []
    for step in range(1, n):
        best = None
        for a_pos, a in enumerate(active):
            for b in active[a_pos + 1 :]:
                if best is None or dist[a, b] < best[0]:
                    best = (dist[a, b], a, b)
        _, a, b = best
        left, right = label[a], label[b]
        if left > 0 and right < 0:
            left, right = right, left
        elif left > 0 and right > 0:
            left, right = min(left, right), max(left, right)
        merges.append((left, right))
        for c in active:
            if c not in (a, b):
                dist[a, c] = dist[c, a] = max(dist[a, c], dist[b, c])
        active.remove(b)
        label[a] = step
    order = [merges[-1][0], merges[-1][1]]
    for step in range(n - 2, 0, -1):
        at = order.index(step)
        order[at : at + 1] = [merges[step - 1][0], merges[step - 1][1]]
    return np.array([-v - 1 for v in order])
