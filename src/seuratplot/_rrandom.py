"""R's default random number generator.

Seurat fixes the seed before it shuffles cells or jitters points, so those
steps are reproducible in R. Reproducing them in Python needs the same
generator. R uses the Mersenne Twister with its own seeding routine, inversion
for normal deviates and rejection sampling for ``sample``.
"""

from __future__ import annotations

import numpy as np
from scipy.special import ndtri

_I2_32M1 = 2.328306437080797e-10
_MT_SCALE = 2.3283064365386963e-10
_BIG = 134217728.0


class RRandom:
    """Stream of random numbers matching ``set.seed(seed)`` in R."""

    def __init__(self, seed: int):
        s = np.uint32(int(seed) & 0xFFFFFFFF)
        mult, one = np.uint32(69069), np.uint32(1)
        with np.errstate(over="ignore"):
            for _ in range(50):
                s = s * mult + one
            state = np.empty(625, dtype=np.uint32)
            for j in range(625):
                s = s * mult + one
                state[j] = s
        self._bitgen = np.random.MT19937()
        self._bitgen.state = {"bit_generator": "MT19937", "state": {"key": state[1:], "pos": 624}}

    def unif(self, n: int) -> np.ndarray:
        """Return ``n`` values of ``runif``."""
        raw = self._bitgen.random_raw(int(n)).astype(np.float64)
        u = raw * _MT_SCALE
        u = np.where(u <= 0.0, 0.5 * _I2_32M1, u)
        return np.where(1.0 - u <= 0.0, 1.0 - 0.5 * _I2_32M1, u)

    def norm(self, n: int) -> np.ndarray:
        """Return ``n`` values of ``rnorm`` (inversion method)."""
        u = self.unif(2 * int(n)).reshape(-1, 2)
        v = np.floor(_BIG * u[:, 0]) + u[:, 1]
        return ndtri(v / _BIG)

    def _unif_index(self, dn: int) -> int:
        if dn <= 0:
            return 0
        bits = int(np.ceil(np.log2(dn)))
        while True:
            value = 0
            n = 0
            while n <= bits:
                value = 65536 * value + int(np.floor(self.unif(1)[0] * 65536))
                n += 16
            if bits < 64:
                value &= (1 << bits) - 1
            if value < dn:
                return value

    def sample(self, n: int) -> np.ndarray:
        """Return a random permutation of ``0..n-1`` matching ``sample(n) - 1``."""
        pool = np.arange(n)
        out = np.empty(n, dtype=np.int64)
        size = n
        for i in range(n):
            j = self._unif_index(size)
            out[i] = pool[j]
            size -= 1
            pool[j] = pool[size]
        return out

    def sample_int_max(self) -> int:
        """Return ``sample.int(.Machine$integer.max, 1)``, used by ggplot2 to seed jitter."""
        return self._unif_index(2147483647) + 1
