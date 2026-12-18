"""Ports of base R, scales and rlang routines used by the summary plots, checked against R's own output."""

from __future__ import annotations

import json

import numpy as np
import pytest
from conftest import DATA, needs_reference_libm

from seuratplot import _rhash, _rmath
from seuratplot._breaks import log_breaks
from seuratplot._dotplot import _ramp_rgb
from seuratplot._exiplot import invert_hex

R = json.load(open(DATA / "r_values" / "summary.json"))
OLD_HASH = json.load(open(DATA / "r_values" / "hash_rlang_1_1.json"))


def _vec(name: str) -> np.ndarray:
    return np.array([float.fromhex(v) for v in R["vectors"][name]])


def _one(text: str) -> float:
    return float.fromhex(text)


@pytest.mark.parametrize("name", ["x1", "x2", "x3", "x4"])
def test_mean_sum_var_are_bit_identical(name):
    x = _vec(name)
    assert _rmath.r_mean(x) == _one(R["mean"][name])
    assert _rmath.r_sum(x) == _one(R["sum"][name])
    assert _rmath.r_var(x) == _one(R["var"][name])
    assert _rmath.bw_nrd0(x) == pytest.approx(_one(R["bw"][name]), rel=1e-14)


@pytest.mark.parametrize("name", ["x1", "x2", "x3"])
def test_scale_is_bit_identical(name):
    x = _vec(name)
    assert np.array_equal(_rmath.r_scale(x), [float.fromhex(v) for v in R["scale"][name]])


# expm1 and log1p come from the C math library of the system, as in R. The stored values are from R on Linux,
# so the last bit is only compared there. Everywhere else the values have to agree closely.
@pytest.mark.parametrize("name", ["x1", "x2", "x3", "x4"])
def test_mean_after_expm1_is_close_on_every_system(name):
    assert _rmath.r_mean(_rmath.expm1(_vec(name))) == pytest.approx(_one(R["mean_expm1"][name]), rel=1e-14)


@pytest.mark.parametrize("name", ["x1", "x2", "x3"])
def test_scale_after_log1p_is_close_on_every_system(name):
    want = [float.fromhex(v) for v in R["scale_log1p"][name]]
    np.testing.assert_allclose(_rmath.r_scale(_rmath.log1p(_vec(name))), want, rtol=1e-12, atol=1e-14)


@needs_reference_libm
@pytest.mark.parametrize("name", ["x1", "x2", "x3", "x4"])
def test_mean_after_expm1_is_bit_identical(name):
    assert _rmath.r_mean(_rmath.expm1(_vec(name))) == _one(R["mean_expm1"][name])


@needs_reference_libm
@pytest.mark.parametrize("name", ["x1", "x2", "x3"])
def test_scale_after_log1p_is_bit_identical(name):
    want = [float.fromhex(v) for v in R["scale_log1p"][name]]
    assert np.array_equal(_rmath.r_scale(_rmath.log1p(_vec(name))), want)


@pytest.mark.parametrize("name", ["x1", "x2", "x3"])
@pytest.mark.parametrize("old", [False, True])
def test_density_matches_r(name, old):
    x = _vec(name)
    want = R["density_old" if old else "density_new"][name]
    at, dens = _rmath.density(x, _rmath.bw_nrd0(x), float(x.min()), float(x.max()), old_coords=old)
    pick = [0, 1, 99, 510, 511]
    np.testing.assert_allclose(at[pick], [float(v) for v in want["x"]], rtol=1e-12)
    np.testing.assert_allclose(dens[pick], [float(v) for v in want["y"]], rtol=1e-9, atol=1e-13)
    assert dens.sum() == pytest.approx(float(want["sum"]), rel=1e-10)


def test_density_versions_differ():
    x = _vec("x2")
    _, new = _rmath.density(x, _rmath.bw_nrd0(x), float(x.min()), float(x.max()))
    _, old = _rmath.density(x, _rmath.bw_nrd0(x), float(x.min()), float(x.max()), old_coords=True)
    assert 1e-5 < np.abs(new - old).max() / new.max() < 1e-2


@pytest.mark.parametrize("name", ["x1", "x2", "x3"])
def test_cut_matches_r(name):
    x = _vec(name)
    assert list(_rmath.cut_number(x, 20)) == R["cut20"][name]
    assert list(_rmath.cut_number(x, 2)) == R["cut2"][name]


def test_hclust_order_matches_r():
    m = np.array([[float.fromhex(v) for v in row] for row in R["hclust"]["matrix"]])
    assert list(_rmath.hclust_order(m) + 1) == R["hclust"]["order_raw"]
    scaled = np.column_stack([_rmath.r_scale(m[:, j]) for j in range(m.shape[1])])
    assert list(_rmath.hclust_order(scaled) + 1) == R["hclust"]["order"]


@pytest.mark.parametrize("case", R["log_breaks"], ids=lambda c: f"{c['range'][0]}-{c['range'][1]}")
def test_log_breaks_match_scales(case):
    got = log_breaks(*case["range"])
    want = np.atleast_1d(np.array(case["breaks"], dtype=float))
    np.testing.assert_allclose(got, want, rtol=1e-12)


def test_hash_matches_rlang():
    frame = _rhash.DataFrame(colour=_rhash.Strings(["#D3D3D3", "#0000FF"]), value=_rhash.Doubles([-0.5, 2.5]))
    objects = {
        "legend": ["Percent Expressed", _rhash.Strings(["0", "25", "50", "75", "100"]), "legend"],
        "strings": ["a", _rhash.Strings(["b", "c"])],
        "utf8": ["café", _rhash.Strings(["x", None]), "legend"],
        "frame": ["Average Expression", _rhash.Strings(["0", "1", "2"]), frame, "colourbar"],
    }
    for name, obj in objects.items():
        assert _rhash.r_hash(obj, walker=True) == R["hash"][name], name
        assert _rhash.r_hash(obj, walker=False) == OLD_HASH[name], name


def test_xxh3_known_values():
    # Published test values of XXH3-128 with seed 0.
    assert _rhash.xxh3_128_hex(b"") == "99aa06d3014798d86001c324468d497f"
    assert _rhash.xxh3_128_hex(b"abc") == "06b05ab6733a618578af5f94892f3950"


def test_xxh3_all_length_classes():
    xxhash = pytest.importorskip("xxhash")
    rng = np.random.default_rng(0)
    for n in [*range(0, 260), 511, 1024, 1025, 2048, 4097, 10000]:
        data = rng.integers(0, 256, n, dtype=np.uint8).tobytes()
        assert _rhash.xxh3_128_hex(data) == xxhash.xxh3_128_hexdigest(data), n


def test_invert_hex_and_ramp():
    assert invert_hex(R["invert"]["input"]) == R["invert"]["output"]
    assert _ramp_rgb("grey", "blue", 20) == R["ramp"]


@pytest.mark.skipif(not _rmath.NATIVE_EXTENDED, reason="This machine has no 80 bit long double to compare with.")
def test_whole_number_sums_match_the_processor(monkeypatch):
    rng = np.random.default_rng(7)
    for trial in range(1500):
        size = int(rng.integers(1, 50))
        kind = trial % 5
        if kind == 0:
            x = rng.normal(size=size)
        elif kind == 1:
            x = np.expm1(rng.exponential(2, size=size)) * (rng.random(size) > 0.4)
        elif kind == 2:
            x = rng.normal(size=size) * 10.0 ** rng.integers(-12, 12, size=size)
        elif kind == 3:
            x = rng.integers(-5, 5, size=size).astype(float) / 3
        else:
            x = rng.normal(1e8, 1e-3, size=size)
        for fn in (_rmath.r_sum, _rmath.r_mean, _rmath.col_mean, _rmath.r_var):
            native = fn(x)
            monkeypatch.setattr(_rmath, "NATIVE_EXTENDED", False)
            whole = fn(x)
            monkeypatch.setattr(_rmath, "NATIVE_EXTENDED", True)
            assert native == whole or (native != native and whole != whole), (fn.__name__, trial)


def test_arch_selects_the_arithmetic_of_r():
    import seuratplot as srt

    x = np.array([0.1, 0.2, 0.3, 1e-9, 4.7, 1e8, -1e8, 0.123456789])
    srt.set_profile(arch="arm64")
    assert not srt.get_profile().long_double
    assert _rmath.r_sum(x) == float(np.cumsum(x)[-1])
    srt.set_profile(arch="x86_64")
    assert srt.get_profile().long_double
    assert _rmath.r_sum(np.array([1.0, 2.0**-60, -1.0])) == 2.0**-60  # a plain double sum would lose the small term
    with pytest.raises(ValueError):
        srt.set_profile(arch="sparc")
