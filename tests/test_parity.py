"""Compare SeuratPlot with stored R references of the same plots.

The references were made by ``validation/r/reference_small.R`` under several
Seurat and ggplot2 versions. Geometry is checked against R's SVG output, text
placement in PDF mode against R's ``pdf()`` device and the rendered image
against R's PNG.
"""

from __future__ import annotations

import json

import numpy as np
import pytest
from cases import small_cases
from conftest import DATA, PROFILES, needs_reference_font, needs_reference_libm, use_profile
from parity import SvgText, compare_geometry, compare_images, figure_elements, figure_panel

CASES = [
    # The order of a dot plot's two legends hangs on the last bit of its numbers.
    pytest.param(profile, path.stem, marks=needs_reference_libm) if path.stem.startswith("dotplot") else (profile, path.stem)
    for profile in PROFILES
    for path in sorted((DATA / profile / "expected").glob("*.json"))
]


def _expected(profile: str, name: str) -> dict:
    raw = json.load(open(DATA / profile / "expected" / f"{name}.json"))
    raw["texts"] = [SvgText(**t) for t in raw["texts"]]
    raw["circles"] = [tuple(c) for c in raw["circles"]]
    raw["polygons"] = [(np.array(verts), fill, width) for verts, fill, width in raw.get("polygons", [])]
    raw["boxes"] = [tuple(b) for b in raw.get("boxes", [])]
    return raw


@needs_reference_font
@pytest.mark.parametrize("profile,name", CASES)
def test_matches_r(profile, name, small_objects, tmp_path):
    use_profile(profile)
    fig = small_cases(small_objects[profile])[name]()
    ref = _expected(profile, name)

    rep = compare_geometry(name, ref, figure_elements(fig))
    assert not rep.text_mismatch, f"texts differ from R: {rep.text_mismatch}"
    assert rep.panel_err < 0.15
    assert rep.text_pos_err < 0.15
    assert rep.text_width_err < 0.15
    assert rep.circle_count[0] == rep.circle_count[1]
    if rep.circle_count[1]:
        assert rep.circle_pos_err < 0.15
        assert rep.circle_r_err < 0.01
        assert rep.circle_stroke_err < 0.01
    assert rep.color_mismatch == 0
    assert rep.polygon_count[0] == rep.polygon_count[1]
    if rep.polygon_count[1]:
        assert rep.polygon_err < 0.15, "violin or ridge outlines differ from R"
    assert rep.box_count[0] == rep.box_count[1]
    if rep.box_count[1]:
        assert rep.box_err < 0.15, "legend key boxes differ from R"

    if "pdf_texts" in ref:
        mine = figure_elements(fig, metrics="afm")
        pdf_ref = {"texts": [SvgText(**t) for t in ref["pdf_texts"]], "circles": [], "panel": ref["pdf_panel"]}
        pdf_rep = compare_geometry(name, pdf_ref, {**mine, "circles": []})
        assert not pdf_rep.text_mismatch, f"texts differ from R's pdf(): {pdf_rep.text_mismatch}"
        assert pdf_rep.panel_err < 0.15
        assert pdf_rep.text_pos_err < 0.15

    png = tmp_path / f"{name}.png"
    fig.savefig(png, dpi=ref["res"])
    want = np.array(ref["raster_panel"])
    got = np.array(figure_panel(fig))
    assert np.abs(want - got).max() < 0.15, "panel differs from R's PNG layout"
    compare_images(DATA / profile / "expected" / f"{name}.png", png, tmp_path / f"{name}_compare.png", rep)
    assert rep.image_mean_diff < 1.5
    assert rep.image_changed < 0.01
