"""The numbers behind the summary plots, compared with the numbers Seurat computed.

DotPlot values are compared bit for bit, which matters because ggplot2 orders
the two legends by a hash of the colour scale's limits. Density curves and
jitter are compared to the precision the references were written with.
"""

from __future__ import annotations

import gzip
import json

import numpy as np
import pandas as pd
import pytest
from cases import small_cases
from conftest import DATA, PROFILES, needs_reference_libm, use_profile

import seuratplot as srt

DOT = [(p, f.name[: -len("_calc.csv")]) for p in PROFILES for f in sorted((DATA / p / "expected").glob("dotplot_*_calc.csv"))]
CURVES = [(p, f.name[: -len("_calc.csv.gz")]) for p in PROFILES for f in sorted((DATA / p / "expected").glob("*_calc.csv.gz"))]


def _hex(column) -> np.ndarray:
    return np.array([float.fromhex(v) if isinstance(v, str) and v not in ("NA", "NaN") else np.nan for v in column])


@needs_reference_libm
@pytest.mark.parametrize("profile,name", DOT)
def test_dotplot_numbers_are_bit_identical(profile, name, small_objects):
    use_profile(profile)
    fig = small_cases(small_objects[profile])[name]()
    mine = srt.plot_data(fig)
    want = pd.read_csv(DATA / profile / "expected" / f"{name}_calc.csv")
    assert list(mine["features.plot"].astype(str)) == list(want["features.plot"].astype(str))
    assert list(mine["id"].astype(str)) == list(want["id"].astype(str))
    for column in ("avg.exp", "pct.exp", "avg.exp.scaled"):
        a, b = mine[column].to_numpy(float), _hex(want[column + ".hex"])
        assert np.array_equal(a, b, equal_nan=True), f"{column} differs from Seurat"
    if "colors" in want:
        assert list(mine["colors"].fillna("NA")) == list(want["colors"].fillna("NA"))


@needs_reference_libm
@pytest.mark.parametrize("profile,name", DOT)
def test_legend_order_follows_ggplot2(profile, name, small_objects):
    use_profile(profile)
    fig = small_cases(small_objects[profile])[name]()
    guides = json.load(open(DATA / profile / "expected" / f"{name}.json"))["guides"]
    node = fig.axes[0].get_axes_locator()
    walker = srt.get_profile().hash_walker
    assert [g.hash(walker) for g in node.guides] == [g["hash"] for g in guides]


@pytest.mark.parametrize("profile,name", CURVES)
def test_density_curves_match_r(profile, name, small_objects):
    use_profile(profile)
    fig = small_cases(small_objects[profile])[name]()
    mine = srt.plot_data(fig)
    with gzip.open(DATA / profile / "expected" / f"{name}_calc.csv.gz", "rt") as fh:
        want = pd.read_csv(fh)
    assert sorted(mine["group"].unique()) == sorted(want["group"].unique())
    for group, ref in want.groupby("group"):
        got = mine[mine["group"] == group]
        assert len(got) == len(ref) == 512
        if name.startswith("vlnplot"):
            np.testing.assert_allclose(got["y"], ref["y"], rtol=1e-10, atol=1e-12)
            np.testing.assert_allclose(got["violinwidth"], ref["violinwidth"], rtol=1e-9, atol=1e-11)
        else:
            np.testing.assert_allclose(got["x"], ref["x"], rtol=1e-10, atol=1e-12)
            np.testing.assert_allclose(got["density"], ref["density"], rtol=1e-9, atol=1e-11 * ref["density"].max())
            np.testing.assert_allclose(got["ymax"], ref["ymax"], rtol=1e-9, atol=1e-11)
    jitter = DATA / profile / "expected" / f"{name}_jitter.csv"
    if jitter.exists():
        points = fig.axes[0].collections[0].get_offsets()[:, 0]
        np.testing.assert_allclose(points, pd.read_csv(jitter)["x"], rtol=0, atol=1e-12)


@needs_reference_libm
@pytest.mark.parametrize("profile,name", [case for case in DOT if case[0] == "s551_gg40"])
def test_dotplot_numbers_without_native_long_double(profile, name, small_objects, monkeypatch):
    """Windows and Apple Silicon have no 80 bit type. The whole number arithmetic must give the same bits."""
    from seuratplot import _rmath

    monkeypatch.setattr(_rmath, "NATIVE_EXTENDED", False)
    use_profile(profile)
    mine = srt.plot_data(small_cases(small_objects[profile])[name]())
    want = pd.read_csv(DATA / profile / "expected" / f"{name}_calc.csv")
    for column in ("avg.exp", "pct.exp", "avg.exp.scaled"):
        assert np.array_equal(mine[column].to_numpy(float), _hex(want[column + ".hex"]), equal_nan=True), column
