"""Numbers that must equal R's output exactly."""

from __future__ import annotations

import json

import numpy as np
import pytest
from conftest import DATA

from seuratplot import hue_pal
from seuratplot._breaks import extended_breaks, format_numbers
from seuratplot._color import ColourRamp, gradient_colors, to_hex
from seuratplot._rrandom import RRandom

R = DATA / "r_values"


def test_hue_pal_matches_scales():
    lines = [line.split() for line in open(R / "hue_pal.txt")]
    assert len(lines) == 64
    for n, expected in enumerate(lines, start=1):
        assert hue_pal(n) == expected


def test_hue_pal_known_values():
    assert hue_pal(3) == ["#F8766D", "#00BA38", "#619CFF"]
    assert hue_pal(4) == ["#F8766D", "#7CAE00", "#00BFC4", "#C77CFF"]
    assert hue_pal(2, direction=-1) == ["#00BFC4", "#F8766D"]
    with pytest.raises(ValueError):
        hue_pal(0)


def test_colour_ramp_matches_scales():
    for case in json.load(open(R / "ramp.json")):
        assert ColourRamp(case["colors"])(case["x"]) == case["out"]


def test_gradient_colors_limits():
    cols = gradient_colors(np.array([0.0, 5.0, 10.0, 11.0]), ["lightgrey", "blue"], (0.0, 10.0))
    assert cols[0] == "#D3D3D3" and cols[2] == "#0000FF" and cols[3] is None
    assert len(set(gradient_colors(np.array([2.0, 2.0]), ["lightgrey", "blue"], (2.0, 2.0)))) == 1


def test_r_colour_names():
    for name, expected in json.load(open(R / "names.json"))["colors"].items():
        assert to_hex(name) == expected
    assert to_hex("#abcdef") == "#ABCDEF"


def test_extended_breaks_and_labels_match_r():
    cases = json.load(open(R / "breaks.json"))
    assert len(cases) == 400
    for case in cases:
        lo, hi = case["dmin"][0], case["dmax"][0]
        breaks = extended_breaks(lo, hi, 5)
        breaks = breaks[(breaks >= lo) & (breaks <= hi)]
        assert len(breaks) == len(case["breaks"])
        assert np.allclose(breaks, case["breaks"], rtol=1e-9, atol=abs(hi - lo) * 1e-9)
        if len(breaks):
            assert format_numbers(case["breaks"]) == case["labels"]


def test_format_numbers_matches_r():
    for case in json.load(open(R / "format.json")):
        assert format_numbers(case["x"]) == case["labels"]


def test_random_numbers_match_r():
    for case in json.load(open(R / "rng.json")):
        seed = case["seed"][0]
        assert np.allclose(RRandom(seed).unif(5), case["unif"], rtol=0, atol=1e-15)
        assert np.allclose(RRandom(seed).norm(5), case["norm"], rtol=0, atol=1e-12)
        assert list(RRandom(seed).sample(300) + 1) == case["perm"]
        assert RRandom(seed).sample_int_max() == case["intmax"][0]
