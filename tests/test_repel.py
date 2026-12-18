"""Labels moved apart with ``repel=True``."""

from __future__ import annotations

import numpy as np
import pytest
from parity import figure_elements
from test_api import make_adata

import seuratplot as srt
from seuratplot import _repel
from seuratplot._rrandom import RRandom


@pytest.fixture()
def adata():
    return make_adata(600, groups=6)


def positions(fig) -> dict:
    groups = {str(i) for i in range(6)}
    return {t.label: (t.x, t.y) for t in figure_elements(fig)["texts"] if t.label in groups and abs(t.size - 11.38) < 0.1}


def test_repel_moves_labels_and_is_repeatable(adata):
    plain = positions(srt.dim_plot(adata, label=True))
    moved = positions(srt.dim_plot(adata, label=True, repel=True))
    again = positions(srt.dim_plot(adata, label=True, repel=True))
    assert moved == again, "the same seed gives the same layout"
    shift = [np.hypot(moved[k][0] - plain[k][0], moved[k][1] - plain[k][1]) for k in plain]
    assert min(shift) > 1, "every label leaves the spot it would cover"
    assert max(shift) < 40, "labels stay near their groups"
    other = positions(srt.dim_plot(adata, label=True, repel=True, seed=5))
    assert other != moved, "another seed starts from other random numbers"


def test_repel_follows_r_random_stream(adata):
    # With shuffle the stream first orders the cells, as in Seurat, and then seeds the labels.
    shuffled = positions(srt.dim_plot(adata, label=True, repel=True, shuffle=True, seed=3))
    plain = positions(srt.dim_plot(adata, label=True, repel=True, seed=3))
    assert shuffled != plain
    # FeaturePlot draws five random letters before the labels get their seed.
    stream = RRandom(11)
    first = stream.sample_int_max()
    feature = RRandom(11)
    for remaining in range(26, 21, -1):
        feature._unif_index(remaining)
    assert feature.sample_int_max() != first
    fig = srt.feature_plot(adata, "gene0", label=True, repel=True, seed=11)
    assert len(positions(fig)) == 6


def test_repel_with_boxes_panels_and_formats(adata, tmp_path):
    boxed = srt.dim_plot(adata, label=True, label_box=True, repel=True)
    assert len(positions(boxed)) == 6
    split = srt.dim_plot(adata, label=True, repel=True, split_by="batch")
    layers = split._seuratplot_repel_layers
    assert [layer.turn for layer in layers] == [0, 1], "each panel takes the next seed from the stream"
    several = srt.feature_plot(adata, ["gene0", "gene1"], label=True, repel=True)
    assert [layer.turn for layer in several._seuratplot_repel_layers] == [0, 1]
    for name, fig in (("boxed", boxed), ("split", split), ("several", several)):
        for ext in ("png", "pdf", "svg"):
            fig.savefig(tmp_path / f"{name}.{ext}")


def test_ggrepel_version_rule():
    assert srt.get_profile().repel_line_in_cm
    assert not srt.set_profile(ggrepel="0.9.6").repel_line_in_cm
    assert srt.set_profile(ggrepel="0.9.7").repel_line_in_cm
    srt.set_profile(ggrepel="0.9.8")


def test_boxes_are_pushed_apart():
    points = [(0.5, 0.5), (0.52, 0.5)]
    boxes = [(0.42, 0.46, 0.58, 0.54), (0.44, 0.46, 0.60, 0.54)]
    noise = RRandom(1).norm(2) * 1e-6
    xs, ys, skipped = _repel.repel_boxes(points, [0.002, 0.002], 1e-9, boxes, noise)
    assert skipped == [False, False]
    placed = [(xs[i] - 0.08, ys[i] - 0.04, xs[i] + 0.08, ys[i] + 0.04) for i in range(2)]
    a, b = placed
    assert not (b[0] <= a[2] and b[1] <= a[3] and b[2] >= a[0] and b[3] >= a[1]), "the boxes no longer overlap"
    for (px, py), box in zip(points, placed, strict=True):
        assert not (box[0] <= px <= box[2] and box[1] <= py <= box[3]), "no box covers its own point"
    assert all(0 <= v <= 1 for box in placed for v in box), "labels stay inside the panel"
    # A label that overlaps too many others is dropped, as in ggrepel.
    many = [(0.5, 0.5)] * 14
    crowd = [(0.4, 0.45, 0.6, 0.55)] * 14
    _, _, dropped = _repel.repel_boxes(many, [0.002] * 14, 1e-9, crowd, RRandom(2).norm(14) * 1e-6, max_iter=50)
    assert any(dropped)


def test_line_geometry():
    box = (0.4, 0.4, 0.6, 0.5)
    assert _repel.line_start((0.5, 0.45), box) == (0.5, 0.45), "a point inside the box needs no line"
    x, y = _repel.line_start((0.5, 0.2), box)
    assert y == 0.4 and x == 0.5
    x, y = _repel.line_start((0.9, 0.45), box)
    assert x == 0.6 and y == 0.45
    end = _repel.toward((1.0, 0.0), (0.0, 0.0), 0.25)
    assert end == pytest.approx((0.25, 0.0))
    assert _repel.panel_point_size(100.0, 100.0, 13.0) == pytest.approx(0.01)
