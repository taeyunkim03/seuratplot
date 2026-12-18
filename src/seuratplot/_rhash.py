"""The hash ggplot2 uses to order legends.

When a plot has more than one legend, ggplot2 sorts them by a hash of each
legend's title, labels and, for a colourbar, its colours and values. The hash
is rlang's, which is XXH3-128 over a byte stream built from those objects. The
order therefore looks arbitrary but is fixed for a given plot, so reproducing
it takes the same byte stream and the same hash. rlang changed how it builds
the byte stream in version 1.3.0, so both ways are implemented.

XXH3 follows the published xxHash specification. Only the unseeded 128 bit
variant with the default secret is needed.
"""

from __future__ import annotations

import struct

_M64 = (1 << 64) - 1
_P32_1 = 0x9E3779B1
_P32_2 = 0x85EBCA77
_P32_3 = 0xC2B2AE3D
_P64_1 = 0x9E3779B185EBCA87
_P64_2 = 0xC2B2AE3D27D4EB4F
_P64_3 = 0x165667B19E3779F9
_P64_4 = 0x85EBCA77C2B2AE63
_P64_5 = 0x27D4EB2F165667C5
_MX1 = 0x165667919E3779F9
_MX2 = 0x9FB21C651E98DF25

_SECRET = bytes.fromhex(
    "b8fe6c3923a44bbe7c01812cf721ad1cded46de9839097db7240a4a4b7b3671f"
    "cb79e64eccc0e578825ad07dccff7221b8084674f743248ee03590e6813a264c"
    "3c2852bb91c300cb88d0658b1b532ea371644897a20df94e3819ef46a9deacd8"
    "a8fa763fe39c343ff9dcbbc7c70b4f1d8a51e04bcdb45931c89f7ec9d9787364"
    "eac5ac8334d3ebc3c581a0fffa1363eb170ddd51b7f0da49d316552629d4689e"
    "2b16be587d47a1fc8ff8b8d17ad031ce45cb3a8f95160428afd7fbcabb4b407e"
)


def _u64(data: bytes, offset: int) -> int:
    return int.from_bytes(data[offset : offset + 8], "little")


def _u32(data: bytes, offset: int) -> int:
    return int.from_bytes(data[offset : offset + 4], "little")


def _bswap64(x: int) -> int:
    return int.from_bytes(x.to_bytes(8, "little"), "big")


def _bswap32(x: int) -> int:
    return int.from_bytes(x.to_bytes(4, "little"), "big")


def _avalanche(x: int) -> int:
    x ^= x >> 37
    x = (x * _MX1) & _M64
    return x ^ (x >> 32)


def _avalanche64(x: int) -> int:
    x ^= x >> 33
    x = (x * _P64_2) & _M64
    x ^= x >> 29
    x = (x * _P64_3) & _M64
    return x ^ (x >> 32)


def _fold(a: int, b: int) -> int:
    product = a * b
    return (product & _M64) ^ (product >> 64)


def _mix_step(data: bytes, offset: int, secret_offset: int) -> int:
    return _fold(_u64(data, offset) ^ _u64(_SECRET, secret_offset), _u64(data, offset + 8) ^ _u64(_SECRET, secret_offset + 8))


def _mix_two(acc: list[int], data: bytes, first: int, second: int, secret_offset: int) -> None:
    acc[0] = (acc[0] + _mix_step(data, first, secret_offset)) & _M64
    acc[1] = (acc[1] + _mix_step(data, second, secret_offset + 16)) & _M64
    acc[0] ^= (_u64(data, second) + _u64(data, second + 8)) & _M64
    acc[1] ^= (_u64(data, first) + _u64(data, first + 8)) & _M64


def _small(data: bytes) -> tuple[int, int]:
    n = len(data)
    if n == 0:
        return (_avalanche64(_u64(_SECRET, 64) ^ _u64(_SECRET, 72)), _avalanche64(_u64(_SECRET, 80) ^ _u64(_SECRET, 88)))
    if n <= 3:
        combined = data[n - 1] | (n << 8) | (data[0] << 16) | (data[n >> 1] << 24)
        swapped = _bswap32(combined)
        rotated = ((swapped << 13) | (swapped >> 19)) & 0xFFFFFFFF
        low = (_u32(_SECRET, 0) ^ _u32(_SECRET, 4)) ^ combined
        high = (_u32(_SECRET, 8) ^ _u32(_SECRET, 12)) ^ rotated
        return _avalanche64(low), _avalanche64(high)
    if n <= 8:
        combined = _u32(data, 0) | (_u32(data, n - 4) << 32)
        value = (_u64(_SECRET, 16) ^ _u64(_SECRET, 24)) ^ combined
        product = value * ((_P64_1 + (n << 2)) & _M64)
        high, low = product >> 64, product & _M64
        high = (high + (low << 1)) & _M64
        low ^= high >> 3
        low ^= low >> 35
        low = (low * _MX2) & _M64
        low ^= low >> 28
        return low, _avalanche(high)
    first, last = _u64(data, 0), _u64(data, n - 8)
    val1 = (_u64(_SECRET, 32) ^ _u64(_SECRET, 40)) ^ first ^ last
    val2 = (_u64(_SECRET, 48) ^ _u64(_SECRET, 56)) ^ last
    product = val1 * _P64_1
    low = ((product & _M64) + ((n - 1) << 54)) & _M64
    high = ((product >> 64) + ((val2 >> 32) << 32) + (val2 & 0xFFFFFFFF) * _P32_2) & _M64
    low ^= _bswap64(high)
    product = low * _P64_2
    low = product & _M64
    high = ((product >> 64) + high * _P64_2) & _M64
    return _avalanche(low), _avalanche(high)


def _medium(data: bytes) -> tuple[int, int]:
    n = len(data)
    acc = [(n * _P64_1) & _M64, 0]
    if n <= 128:
        for i in range(((n - 1) >> 5), -1, -1):
            _mix_two(acc, data, i * 16, n - i * 16 - 16, i * 32)
    else:
        for i in range(4):
            _mix_two(acc, data, i * 32, i * 32 + 16, i * 32)
        acc[0], acc[1] = _avalanche(acc[0]), _avalanche(acc[1])
        for i in range(4, n >> 5):
            _mix_two(acc, data, i * 32, i * 32 + 16, (i - 4) * 32 + 3)
        _mix_two(acc, data, n - 16, n - 32, 103)
    low = (acc[0] + acc[1]) & _M64
    high = (acc[0] * _P64_1 + acc[1] * _P64_4 + n * _P64_2) & _M64
    return _avalanche(low), (-_avalanche(high)) & _M64


def _accumulate(acc: list[int], data: bytes, offset: int, secret_offset: int) -> None:
    for i in range(8):
        lane = _u64(data, offset + 8 * i)
        value = lane ^ _u64(_SECRET, secret_offset + 8 * i)
        acc[i ^ 1] = (acc[i ^ 1] + lane) & _M64
        acc[i] = (acc[i] + (value & 0xFFFFFFFF) * (value >> 32)) & _M64


def _merge(acc: list[int], init: int, secret_offset: int) -> int:
    result = init
    for i in range(4):
        first = acc[2 * i] ^ _u64(_SECRET, secret_offset + 16 * i)
        second = acc[2 * i + 1] ^ _u64(_SECRET, secret_offset + 16 * i + 8)
        result += _fold(first, second)
    return _avalanche(result & _M64)


def _large(data: bytes) -> tuple[int, int]:
    n = len(data)
    acc = [_P32_3, _P64_1, _P64_2, _P64_3, _P64_4, _P32_2, _P64_5, _P32_1]
    stripes_per_block = (len(_SECRET) - 64) // 8
    block = 64 * stripes_per_block
    start = 0
    while n - start > block:
        for s in range(stripes_per_block):
            _accumulate(acc, data, start + 64 * s, 8 * s)
        for i in range(8):
            value = acc[i] ^ (acc[i] >> 47) ^ _u64(_SECRET, len(_SECRET) - 64 + 8 * i)
            acc[i] = (value * _P32_1) & _M64
        start += block
    for s in range((n - start - 1) // 64):
        _accumulate(acc, data, start + 64 * s, 8 * s)
    _accumulate(acc, data, n - 64, len(_SECRET) - 71)
    low = _merge(acc, (n * _P64_1) & _M64, 11)
    high = _merge(acc, ~(n * _P64_2) & _M64, len(_SECRET) - 75)
    return low, high


def xxh3_128_hex(data: bytes) -> str:
    """XXH3-128 of ``data`` with the default seed, as 32 hex digits."""
    n = len(data)
    low, high = _small(data) if n <= 16 else _medium(data) if n <= 240 else _large(data)
    return f"{high:016x}{low:016x}"


# ------------------------------------------------------------ R serialization
_CHARSXP, _INTSXP, _REALSXP, _STRSXP, _VECSXP = 9, 13, 14, 16, 19
_NA_INT = -(2**31)


class Strings(list):
    """An R character vector."""


class Doubles(list):
    """An R numeric vector."""


class DataFrame(dict):
    """An R data frame given as named columns of equal length."""


class _Writer:
    def __init__(self):
        self.parts: list[bytes] = []
        self.symbols: list[str] = []

    def int(self, value: int) -> None:
        self.parts.append(struct.pack("<i", value))

    def flags(self, kind: int, *, levels: int = 0, is_object: bool = False, attributes: bool = False, tag: bool = False) -> None:
        self.int(kind | (levels << 12) | (0x100 if is_object else 0) | (0x200 if attributes else 0) | (0x400 if tag else 0))

    def char(self, value: str | None) -> None:
        if value is None:
            self.flags(_CHARSXP)
            self.int(-1)
            return
        raw = value.encode("utf-8")
        self.flags(_CHARSXP, levels=64 if value.isascii() else 8)
        self.int(len(raw))
        self.parts.append(raw)

    def strings(self, values) -> None:
        self.flags(_STRSXP)
        self.int(len(values))
        for value in values:
            self.char(value)

    def symbol(self, name: str) -> None:
        if name in self.symbols:
            self.int(((self.symbols.index(name) + 1) << 8) | 0xFF)
            return
        self.symbols.append(name)
        self.int(1)
        self.char(name)

    def attribute(self, name: str, write_value) -> None:
        self.flags(2, tag=True)
        self.symbol(name)
        write_value()

    def item(self, obj) -> None:
        if isinstance(obj, DataFrame):
            columns = list(obj.values())
            self.flags(_VECSXP, is_object=True, attributes=True)
            self.int(len(columns))
            for column in columns:
                self.item(column)
            rows = len(columns[0]) if columns else 0
            self.attribute("names", lambda: self.strings(list(obj.keys())))
            self.attribute("class", lambda: self.strings(["data.frame"]))

            def row_names():
                self.flags(_INTSXP)
                self.int(2)
                self.int(_NA_INT)
                self.int(-rows)

            self.attribute("row.names", row_names)
            self.int(254)
        elif isinstance(obj, Doubles):
            self.flags(_REALSXP)
            self.int(len(obj))
            self.parts.append(struct.pack(f"<{len(obj)}d", *obj))
        elif isinstance(obj, str):
            self.strings([obj])
        elif isinstance(obj, Strings):
            self.strings(obj)
        elif isinstance(obj, (list, tuple)):
            self.flags(_VECSXP)
            self.int(len(obj))
            for value in obj:
                self.item(value)
        else:
            raise TypeError(f"cannot serialize {type(obj).__name__}")


def serialize(obj) -> bytes:
    """Body of R's ``serialize(obj, NULL, xdr = FALSE, version = 3)`` without its header."""
    writer = _Writer()
    writer.item(obj)
    return b"".join(writer.parts)


# ------------------------------------------------------- rlang 1.3.0 and later
def _walk(obj, out: list[bytes]) -> None:
    """Feed an object the way rlang's own walker does since version 1.3.0."""

    def head(kind: int, length: int) -> None:
        out.append(struct.pack("<iiq", kind, 0, length))

    def strings(values) -> None:
        head(_STRSXP, len(values))
        for value in values:
            if value is None:
                out.append(struct.pack("<i", 1))
                continue
            raw = value.encode("utf-8")
            out.append(struct.pack("<iii", 0, 0 if value.isascii() else 1, len(raw)))
            out.append(raw)

    def symbol(name: str) -> None:
        raw = name.encode("utf-8")
        out.append(struct.pack("<iii", 1, 0, len(raw)))
        out.append(raw)

    if isinstance(obj, DataFrame):
        columns = list(obj.values())
        head(_VECSXP, len(columns))
        for column in columns:
            _walk(column, out)
        symbol("names")
        strings(list(obj.keys()))
        symbol("class")
        strings(["data.frame"])
        symbol("row.names")
        head(_INTSXP, 2)
        out.append(struct.pack("<ii", _NA_INT, -(len(columns[0]) if columns else 0)))
    elif isinstance(obj, Doubles):
        head(_REALSXP, len(obj))
        out.append(struct.pack(f"<{len(obj)}d", *(0.0 if v == 0 else v for v in obj)))
    elif isinstance(obj, str):
        strings([obj])
    elif isinstance(obj, Strings):
        strings(obj)
    elif isinstance(obj, (list, tuple)):
        head(_VECSXP, len(obj))
        for value in obj:
            _walk(value, out)
    else:
        raise TypeError(f"cannot hash {type(obj).__name__}")


def r_hash(obj, walker: bool = True) -> str:
    """``rlang::hash`` of a list made of strings, character vectors, numeric vectors and data frames.

    ``walker`` selects the algorithm of rlang 1.3.0 and later. Older versions
    hashed R's serialization of the object.
    """
    if not walker:
        return xxh3_128_hex(serialize(obj))
    out: list[bytes] = []
    _walk(obj, out)
    return xxh3_128_hex(b"".join(out))


def legend_hash(title: str, labels: list[str], walker: bool = True, name: str = "legend") -> str:
    """Hash ggplot2 gives a legend guide."""
    return r_hash([title, Strings(labels), name], walker)


def colourbar_hash(title: str, labels: list[str], colours: list[str], values: list[float], walker: bool = True) -> str:
    """Hash ggplot2 gives a colourbar guide."""
    return r_hash([title, Strings(labels), DataFrame(colour=Strings(colours), value=Doubles(values)), "colourbar"], walker)
