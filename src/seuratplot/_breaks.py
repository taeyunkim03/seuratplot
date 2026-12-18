"""Axis breaks and number labels that follow ggplot2.

ggplot2 picks continuous axis breaks with the extended Wilkinson algorithm of
Talbot, Lin and Hanrahan (2010), in the form used by the R package labeling,
and it formats the labels with base R's ``format``.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

_Q = (1, 5, 2, 2.5, 4, 3)
_W = (0.25, 0.2, 0.5, 0.05)
_EPS = np.finfo(float).eps * 100


def _simplicity(q: float, j: int, lmin: float, lmax: float, lstep: float) -> float:
    n = len(_Q)
    i = _Q.index(q) + 1
    rem = math.fmod(lmin, lstep)
    if rem < 0:
        rem += lstep
    v = 1 if ((rem < _EPS or lstep - rem < _EPS) and lmin <= 0 and lmax >= 0) else 0
    return 1 - (i - 1) / (n - 1) - j + v


def _simplicity_max(q: float, j: int) -> float:
    n = len(_Q)
    i = _Q.index(q) + 1
    return 1 - (i - 1) / (n - 1) - j + 1


def _coverage(dmin: float, dmax: float, lmin: float, lmax: float) -> float:
    rng = dmax - dmin
    return 1 - 0.5 * ((dmax - lmax) ** 2 + (dmin - lmin) ** 2) / ((0.1 * rng) ** 2)


def _coverage_max(dmin: float, dmax: float, span: float) -> float:
    rng = dmax - dmin
    if span > rng:
        half = (span - rng) / 2
        return 1 - 0.5 * (half**2 + half**2) / ((0.1 * rng) ** 2)
    return 1


def _density(k: int, m: int, dmin: float, dmax: float, lmin: float, lmax: float) -> float:
    r = (k - 1) / (lmax - lmin)
    rt = (m - 1) / (max(lmax, dmax) - min(dmin, lmin))
    return 2 - max(r / rt, rt / r)


def _density_max(k: int, m: int) -> float:
    return 2 - (k - 1) / (m - 1) if k >= m else 1


def extended_breaks(dmin: float, dmax: float, m: int = 5) -> np.ndarray:
    """Return axis breaks for the range ``[dmin, dmax]`` aiming for ``m`` labels."""
    if dmin > dmax:
        dmin, dmax = dmax, dmin
    if dmax - dmin < _EPS or (dmax - dmin) > math.sqrt(np.finfo(float).max):
        return np.linspace(dmin, dmax, m)

    w = _W
    best = None
    best_score = -2.0
    j = 1
    done = False
    while not done:
        for q in _Q:
            sm = _simplicity_max(q, j)
            if w[0] * sm + w[1] + w[2] + w[3] < best_score:
                done = True
                break
            k = 2
            while True:
                dm = _density_max(k, m)
                if w[0] * sm + w[1] + w[2] * dm + w[3] < best_score:
                    break
                delta = (dmax - dmin) / (k + 1) / j / q
                z = math.ceil(math.log10(delta))
                while True:
                    step = j * q * 10.0**z
                    cm = _coverage_max(dmin, dmax, step * (k - 1))
                    if w[0] * sm + w[1] * cm + w[2] * dm + w[3] < best_score:
                        break
                    min_start = math.floor(dmax / step) * j - (k - 1) * j
                    max_start = math.ceil(dmin / step) * j
                    if min_start > max_start:
                        z += 1
                        continue
                    for start in range(int(min_start), int(max_start) + 1):
                        lmin = start * (step / j)
                        lmax = lmin + step * (k - 1)
                        s = _simplicity(q, j, lmin, lmax, step)
                        c = _coverage(dmin, dmax, lmin, lmax)
                        g = _density(k, m, dmin, dmax, lmin, lmax)
                        score = w[0] * s + w[1] * c + w[2] * g + w[3] * 1
                        if score > best_score:
                            best_score = score
                            best = (lmin, lmax, step)
                    z += 1
                k += 1
        j += 1

    lmin, lmax, lstep = best
    n = int(math.floor((lmax - lmin) / lstep + 1e-10)) + 1
    return lmin + lstep * np.arange(n)


def _sig_digits_needed(x: float, digits: int = 7) -> tuple[int, int]:
    """Return (exponent, significant digits) R needs to show ``x`` to ``digits`` figures."""
    if x == 0:
        return 0, 1
    ax = abs(x)
    mant, exp = f"{ax:.{digits - 1}e}".split("e")
    e10 = int(exp)
    sig = len(mant.replace(".", "").rstrip("0")) or 1
    return e10, sig


def format_numbers(values: Sequence[float], digits: int = 7) -> list[str]:
    """Format numbers like ``format(x, trim = TRUE)`` in R.

    All values share one number of decimals, chosen as the smallest that shows
    each value to seven significant digits. Scientific notation is used when it
    is narrower than the fixed form, as R does.
    """
    vals = [float(v) for v in values]
    finite = [v for v in vals if math.isfinite(v)]
    if not finite:
        return ["NA" if math.isnan(v) else str(v) for v in vals]
    neg = any(v < 0 for v in finite)
    rgt = 0
    left = 1
    mxsl = 1
    mxe, mne = -(10**9), 10**9
    for v in finite:
        e10, sig = _sig_digits_needed(v, digits)
        rgt = max(rgt, sig - e10 - 1)
        left = max(left, max(e10 + 1, 1) + (1 if v < 0 else 0))
        mxsl = max(mxsl, sig)
        mxe, mne = max(mxe, e10), min(mne, e10)
    rgt = max(rgt, 0)
    fixed_width = left + (rgt + 1 if rgt else 0)
    exp_digits = 2 if max(abs(mxe), abs(mne)) < 100 else 3
    sci_width = neg + (mxsl + 1 if mxsl > 1 else 1) + 2 + exp_digits
    out = []
    for v in vals:
        if math.isnan(v):
            out.append("NA")
        elif math.isinf(v):
            out.append("Inf" if v > 0 else "-Inf")
        elif fixed_width <= sci_width:
            text = f"{v:.{rgt}f}"
            out.append(text[1:] if text.startswith("-") and float(text) == 0 else text)
        else:
            mant, exp = f"{v:.{mxsl - 1}e}".split("e")
            sign = "-" if int(exp) < 0 else "+"
            out.append(f"{mant}e{sign}{abs(int(exp)):0{exp_digits}d}")
    return out


def _powers(base: float, exponents) -> np.ndarray:
    """Powers through the C library one at a time, as R computes them.

    numpy's vectorised power can be off in the last bit on some builds, which is enough
    to push a break just outside the range.
    """
    return np.array([float(base) ** float(e) for e in exponents])


def log_breaks(lo: float, hi: float, n: int = 5, base: float = 10.0) -> np.ndarray:
    """Breaks of a log scale as ``scales::breaks_log`` picks them for the range ``lo`` to ``hi``."""
    if not (np.isfinite(lo) and np.isfinite(hi)) or lo <= 0:
        return np.array([])
    log = math.log10 if base == 10 else (lambda v: math.log(v) / math.log(base))
    rng = (log(lo), log(hi))
    low, high = math.floor(rng[0]), math.ceil(rng[1])
    if high == low:
        return np.array([float(base) ** low])

    def relevant(breaks: np.ndarray) -> np.ndarray:
        return (base ** rng[0] <= breaks) & (breaks <= base ** rng[1])

    by = (high - low) // n + 1
    while True:
        breaks = _powers(base, np.arange(low, high + 1e-9, by))
        if relevant(breaks).sum() >= n - 2:
            return breaks
        if by <= 1:
            break
        by -= 1

    if base <= 2:
        return _powers(base, np.arange(low, high + 1))
    steps = [1.0]
    candidates = [float(c) for c in range(2, int(base))]
    breaks = np.array([])
    while candidates:

        def delta(x: float, steps=steps) -> float:
            return float(np.min(np.diff([log(v) for v in sorted([x, *steps, base])])))

        scores = [delta(c) for c in candidates]
        best = int(np.argmax(scores))
        steps.append(candidates.pop(best))
        breaks = np.outer(_powers(base, np.arange(low, high + 1)), steps).T.ravel()
        if relevant(breaks).sum() >= n - 2:
            break
    if relevant(breaks).sum() >= n - 2:
        breaks = np.sort(breaks)
        inside = np.flatnonzero(relevant(breaks))
        first = max(int(np.flatnonzero(base ** rng[0] <= breaks).min()) - 1, 0)
        last = min(int(inside.max()) + 1, len(breaks) - 1)
        return breaks[first : last + 1]
    return extended_breaks(base ** rng[0], base ** rng[1], n)
