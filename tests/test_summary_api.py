"""Behaviour of the summary plots that does not need an R reference."""

from __future__ import annotations

import time
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure
from test_api import make_adata

import seuratplot as srt
from seuratplot._ggplot import node_of
from seuratplot._guides import Colorbar, Legend

GENES = [f"gene{i}" for i in range(6)]


@pytest.fixture()
def adata():
    return make_adata()


def test_summary_plots_return_figures_and_save(adata, tmp_path):
    figs = [
        srt.dot_plot(adata, GENES),
        srt.rotated_axis(srt.dot_plot(adata, GENES, group_by="batch", cols="RdBu", scale_by="size")),
        srt.dot_plot(adata, {"first": GENES[:2], "second": GENES[2:5]}, cluster_idents=True),
        srt.dot_plot(adata, GENES, split_by="batch", cols=["blue", "red"]),
        srt.vln_plot(adata, "gene1"),
        srt.vln_plot(adata, "depth", split_by="batch", pt_size=0.5, alpha=0.5),
        srt.vln_plot(adata, "gene2", split_by="batch", split_plot=True, pt_size=0, log=True),
        srt.ridge_plot(adata, "gene1"),
        srt.ridge_plot(adata, "depth", group_by="batch", log=True, sort=True),
    ]
    for i, fig in enumerate(figs):
        assert isinstance(fig, Figure)
        for ext in ("png", "pdf", "svg"):
            out = tmp_path / f"plot{i}.{ext}"
            fig.savefig(out)
            assert out.stat().st_size > 1000


def test_seurat_style_aliases():
    assert srt.DotPlot is srt.dot_plot
    assert srt.VlnPlot is srt.vln_plot
    assert srt.RidgePlot is srt.ridge_plot
    assert srt.RotatedAxis is srt.rotated_axis


def test_dotplot_table_follows_seurat_definitions(adata):
    table = srt.plot_data(srt.dot_plot(adata, GENES))
    assert list(table.columns) == ["avg.exp", "pct.exp", "features.plot", "id", "avg.exp.scaled"]
    assert len(table) == len(GENES) * 4
    x = adata[adata.obs["leiden"] == "2", "gene3"].X.ravel()
    row = table[(table["id"] == "2") & (table["features.plot"] == "gene3")].iloc[0]
    assert row["avg.exp"] == pytest.approx(np.expm1(x).mean(), rel=1e-12)
    assert row["pct.exp"] == pytest.approx(100 * (x > 0).mean(), rel=1e-12)
    # scaled across the four groups of one feature, then clipped
    one = table[table["features.plot"] == "gene3"]
    z = np.log1p(one["avg.exp"])
    np.testing.assert_allclose(one["avg.exp.scaled"], ((z - z.mean()) / z.std(ddof=1)).clip(-2.5, 2.5), rtol=1e-10)


def test_dotplot_scaling_follows_the_seurat_version(adata):
    new = srt.plot_data(srt.dot_plot(adata, GENES))
    srt.set_profile(seurat="4.4.0")
    old = srt.plot_data(srt.dot_plot(adata, GENES))
    one = old[old["features.plot"] == "gene3"]
    z = one["avg.exp"]
    np.testing.assert_allclose(one["avg.exp.scaled"], ((z - z.mean()) / z.std(ddof=1)).clip(-2.5, 2.5), rtol=1e-10)
    assert not np.allclose(new["avg.exp.scaled"], old["avg.exp.scaled"])


def test_dotplot_options(adata):
    table = srt.plot_data(srt.dot_plot(adata, GENES, scale=False))
    np.testing.assert_allclose(table["avg.exp.scaled"], np.log1p(table["avg.exp"]), rtol=1e-12)
    table = srt.plot_data(srt.dot_plot(adata, GENES, col_min=-0.5, col_max=0.5))
    assert table["avg.exp.scaled"].between(-0.5, 0.5).all()
    table = srt.plot_data(srt.dot_plot(adata, GENES, dot_min=0.99))
    assert table["pct.exp"].isna().any()
    table = srt.plot_data(srt.dot_plot(adata, GENES, idents=["0", "3"]))
    assert list(table["id"].cat.categories) == ["0", "3"]
    table = srt.plot_data(srt.dot_plot(adata, GENES, scale_min=20, scale_max=60))
    assert table["pct.exp"].between(20, 60).all()
    # Seurat stops when dot.min and scale.min are combined. Here the empty dots stay empty.
    table = srt.plot_data(srt.dot_plot(adata, GENES, dot_min=0.99, scale_min=10))
    assert table["pct.exp"].isna().any()


def test_dotplot_legends(adata):
    node = node_of(srt.dot_plot(adata, GENES))
    kinds = {type(g) for g in node.guides}
    assert kinds == {Legend, Colorbar}
    titles = {g.title for g in node.guides}
    assert titles == {"Percent Expressed", "Average Expression"}
    hashes = [g.hash() for g in node.guides]
    assert hashes == sorted(hashes), "legends are ordered by their hash, as in ggplot2"
    split = node_of(srt.dot_plot(adata, GENES, split_by="batch", cols=["blue", "red"]))
    assert [type(g) for g in split.guides] == [Legend]
    assert split.ax.yaxis.label.get_text() == "Split Identity"


def test_dotplot_split_rows_and_colors(adata):
    table = srt.plot_data(srt.dot_plot(adata, GENES, split_by="batch", cols=["blue", "red"]))
    levels = list(table["id"].cat.categories)
    assert len(levels) == 8 and set(levels[:2]) == {"0_a", "0_B"}, "one row per group and split, group by group"
    assert table["colors"].str.match(r"^#[0-9A-F]{6}$").all()
    with pytest.raises(ValueError, match="at least 2 colors"):
        srt.dot_plot(adata, GENES, split_by="batch", cols=["blue"])


def test_dotplot_errors_and_warnings(adata):
    with pytest.raises(ValueError, match="scale_by"):
        srt.dot_plot(adata, GENES, scale_by="area")
    with pytest.raises(KeyError):
        srt.dot_plot(adata, ["gene1", "not_a_gene"])
    with pytest.raises(KeyError):
        srt.dot_plot(adata, GENES, group_by="missing")
    with pytest.warns(UserWarning, match="Only one identity"):
        table = srt.plot_data(srt.dot_plot(adata, GENES, idents=["1"]))
    np.testing.assert_allclose(table["avg.exp.scaled"], np.log1p(table["avg.exp"]))


def test_grouped_dotplot_panels_follow_the_figure_size(adata):
    fig = srt.dot_plot(adata, {"a": GENES[:1], "b": GENES[1:4]}, figsize=(7, 4))
    node = node_of(fig)
    fig.canvas.draw()
    (x1, w1), (x2, w2) = node._facet_spans
    assert w2 / w1 == pytest.approx(3.2 / 1.2)
    gap = x2 - (x1 + w1)
    fig.set_size_inches(10, 4)
    fig.canvas.draw()
    (x1, w1), (x2, w2) = node._facet_spans
    assert x2 - (x1 + w1) == pytest.approx(gap), "the gap between panels is a fixed length"
    assert w2 / w1 == pytest.approx(3.2 / 1.2)


def test_violin_values_get_seurat_noise(adata):
    fig = srt.vln_plot(adata, "gene1", pt_size=1)
    points = fig.axes[0].collections[0].get_offsets()
    raw = adata[:, "gene1"].X.ravel()
    assert len(points) == adata.n_obs
    assert np.abs(points[:, 1] - raw).max() < 1e-4
    assert np.abs(points[:, 1] - raw).max() > 0
    again = srt.vln_plot(adata, "gene1", pt_size=1).axes[0].collections[0].get_offsets()
    assert np.array_equal(points, again), "noise and jitter use fixed seeds"
    quiet = srt.vln_plot(adata, "gene1", pt_size=1, add_noise=False).axes[0].collections[0].get_offsets()
    assert np.array_equal(quiet[:, 1], raw)
    codes = adata.obs["leiden"].cat.codes.to_numpy() + 1
    assert np.abs(points[:, 0] - codes).max() <= 0.4


def test_violin_point_size_default_and_off(adata):
    assert len(srt.vln_plot(adata, "gene1", pt_size=0).axes[0].collections) == 0
    fig = srt.vln_plot(adata, "gene1")
    size, _ = fig.axes[0].collections[0].seuratplot_points
    assert np.all(size == 1.0), "1583 / number of genes, capped at one"


def test_violin_layout_and_labels(adata):
    fig = srt.vln_plot(adata, "gene1", pt_size=0)
    node = node_of(fig)
    assert node.x_text_angle == 45
    assert fig.axes[0].get_title() == "gene1"
    assert fig.axes[0].get_ylabel() == "Expression Level"
    assert fig.axes[0].get_xlabel() == "Identity"
    assert [k.label for k in node.guides[0].keys] == ["0", "1", "2", "3"]
    assert srt.vln_plot(adata, "depth", pt_size=0).axes[0].get_ylabel() == ""
    assert srt.vln_plot(adata, "PC_1", pt_size=0).axes[0].get_ylabel() == "Embeddings Value"


def test_violin_options(adata):
    fig = srt.vln_plot(adata, "gene1", pt_size=0, y_max=1.0)
    assert fig.axes[0].get_ylim()[1] == pytest.approx(1.0 + 0.05 * (1.0 - fig.axes[0].get_ylim()[0] - 0.05) / 1.05, abs=0.06)
    table = srt.plot_data(fig)
    assert table["y"].max() <= 1.0
    means = adata.to_df()["gene1"].groupby(adata.obs["leiden"], observed=True).mean()
    order = [t for t in node_of(srt.vln_plot(adata, "gene1", pt_size=0, sort=True)).ax.xaxis.get_major_formatter().seq]
    assert order == list(means.sort_values(ascending=False).index)
    reverse = [t for t in node_of(srt.vln_plot(adata, "gene1", pt_size=0, sort="decreasing")).ax.xaxis.get_major_formatter().seq]
    assert reverse == order[::-1], "Seurat's 'decreasing' puts the lowest mean first"
    keys = (
        node_of(srt.vln_plot(adata, "gene1", pt_size=0, cols={"0": "red", "1": "blue", "2": "green", "3": "black"}))
        .guides[0]
        .keys
    )
    assert [k.fill for k in keys] == ["#FF0000", "#0000FF", "#00FF00", "#000000"]
    with pytest.raises(ValueError, match="Insufficient values"):
        srt.vln_plot(adata, "gene1", cols=["red"])


def test_split_violin_colors_and_halves(adata):
    node = node_of(srt.vln_plot(adata, "gene1", split_by="batch", pt_size=0))
    keys = node.guides[0].keys
    assert [k.label for k in keys] == ["a", "B"]
    assert [k.fill for k in keys] == ["#F8766D", "#078992"], "the second colour is the inverse of the first"
    assert len(node.ax.patches) == 8
    widths = [np.ptp(p.get_xy()[:, 0]) for p in node.ax.patches]
    assert max(widths) == pytest.approx(0.45)
    half = node_of(srt.vln_plot(adata, "gene1", split_by="batch", split_plot=True, pt_size=0))
    for patch in half.ax.patches:
        xs = patch.get_xy()[:, 0]
        assert np.ptp(xs) <= 0.45 + 1e-9
        centre = round(float(xs[0]))
        assert np.all(xs <= centre + 1e-9) or np.all(xs >= centre - 1e-9)


def test_split_violin_numbering_follows_the_seurat_version(adata):
    def sides():
        node = node_of(srt.vln_plot(adata, "gene1", split_by="batch", split_plot=True, pt_size=0))
        return [bool(np.all(p.get_xy()[:, 0] <= round(float(p.get_xy()[0, 0])) + 1e-9)) for p in node.ax.patches]

    srt.set_profile(seurat="5.3.0")
    assert sides() == [True, False] * 4, "one half on each side of every group"
    srt.set_profile(seurat="5.5.1")
    assert sides() == [True, False] * 2 + [True, False] * 2, "halves alternate by group, as Seurat 5.4 and later draw them"


def test_ridge_plot_layout(adata):
    fig = srt.ridge_plot(adata, "gene1")
    node = node_of(fig)
    table = srt.plot_data(fig)
    assert node.theme.panel_grid and not node.theme.axis_line
    assert fig.axes[0].get_xlabel() == "Expression Level" and fig.axes[0].get_ylabel() == "Identity"
    assert set(table["group"]) == {1, 2, 3, 4}
    assert (table.groupby("group")["x"].agg(["min", "max"]).nunique() == 1).all(), "all ridges share one grid"
    heights = (table["ymax"] - table["ymin"]).max()
    assert heights == pytest.approx(4.0), "the tallest ridge is four group steps high"
    assert fig.axes[0].get_xlim() == (table["x"].min(), table["x"].max())


def test_ridge_y_max_follows_the_seurat_version(adata):
    base = srt.ridge_plot(adata, "gene1", y_max=1.0).axes[0].get_xlim()
    srt.set_profile(seurat="6.0.1")
    capped = srt.ridge_plot(adata, "gene1", y_max=1.0).axes[0].get_xlim()
    assert base[1] > 1.0 and capped[1] == 1.0


def test_draw_into_existing_axes(adata):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    assert srt.dot_plot(adata, GENES, ax=axes[0]) is fig
    assert srt.vln_plot(adata, "gene1", ax=axes[1]) is fig
    assert srt.ridge_plot(adata, "gene1", ax=axes[2]) is fig
    fig.canvas.draw()


def test_no_legend_and_plot_data(adata):
    fig = srt.no_legend(srt.vln_plot(adata, "gene1", pt_size=0))
    assert not node_of(fig).show_legend
    assert isinstance(srt.plot_data(fig), pd.DataFrame)
    assert srt.plot_data(srt.dim_plot(adata)) is None


def test_constant_feature_warns_and_draws(adata):
    adata.obs["flat"] = 2.0
    with pytest.warns(UserWarning, match="same value"):
        fig = srt.vln_plot(adata, "flat", pt_size=0)
    fig.canvas.draw()


def test_tiny_groups_are_dropped_like_ggplot2(adata):
    labels = adata.obs["leiden"].astype(str).to_numpy()
    labels[0] = "solo"
    adata.obs["tiny"] = labels
    with pytest.warns(UserWarning, match="fewer than two"):
        fig = srt.vln_plot(adata, "gene1", group_by="tiny", pt_size=0)
    assert len(fig.axes[0].patches) == 4
    assert len(node_of(fig).guides[0].keys) == 5, "the group keeps its legend entry and axis position"


def test_summary_plots_scale_to_many_cells():
    big = make_adata(n=200_000, groups=12)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        start = time.perf_counter()
        srt.dot_plot(big, GENES).canvas.draw()
        srt.vln_plot(big, "gene1", pt_size=0).canvas.draw()
        srt.ridge_plot(big, "gene1").canvas.draw()
        assert time.perf_counter() - start < 60


def test_violin_points_as_an_image(adata, tmp_path, monkeypatch):
    from matplotlib.collections import PathCollection

    from seuratplot import _exiplot
    from seuratplot._rlayer import PointImage

    fig = srt.vln_plot(adata, "gene0", raster=True, figsize=(6, 4))
    ax = fig.axes[0]
    images = [a for a in ax.get_children() if isinstance(a, PointImage)]
    assert len(images) == 1 and not [a for a in ax.collections if isinstance(a, PathCollection)]
    fig.canvas.draw()
    box, size = ax.get_position(), fig.get_size_inches()
    bitmap = images[0].bitmap()
    assert bitmap.shape[:2] == (int(box.height * size[1] * 300 + 0.5), int(box.width * size[0] * 300 + 0.5))
    assert bitmap[..., 3].max() == 255 and bitmap[..., :3].max() == 0, "black points on a clear background"

    srt.set_profile(seurat="5.1.0")
    old = srt.vln_plot(adata, "gene0", raster=True, figsize=(6, 4))
    old.canvas.draw()
    coarse = next(a for a in old.axes[0].get_children() if isinstance(a, PointImage)).bitmap()
    assert coarse.shape[1] == int(box.width * size[0] * 72.27 + 0.5), "before Seurat 5.3.0 the image has 72.27 dots per inch"
    srt.set_profile(seurat="5.5.1")
    own = srt.vln_plot(adata, "gene0", raster=True, raster_dpi=150, figsize=(6, 4))
    own.canvas.draw()
    assert next(a for a in own.axes[0].get_children() if isinstance(a, PointImage)).bitmap().shape[1] == int(
        box.width * size[0] * 150 + 0.5
    )

    # The default turns the image on above 100,000 cells and leaves it off below.
    assert not [a for a in srt.vln_plot(adata, "gene0").axes[0].get_children() if isinstance(a, PointImage)]
    monkeypatch.setattr(_exiplot, "RASTER_THRESHOLD", 100)
    assert [a for a in srt.vln_plot(adata, "gene0").axes[0].get_children() if isinstance(a, PointImage)]
    assert not [a for a in srt.vln_plot(adata, "gene0", raster=False).axes[0].get_children() if isinstance(a, PointImage)]
    for call in (
        lambda: srt.vln_plot(adata, "gene0", split_by="batch", raster=True),
        lambda: srt.vln_plot(adata, GENES[:2], raster=True),
    ):
        for ext in ("png", "pdf", "svg"):
            call().savefig(tmp_path / f"points.{ext}")
    assert (tmp_path / "points.pdf").stat().st_size < 400_000


def test_smooth_scaling_and_cairo_circles():
    from seuratplot._rimage import resample_bilinear, resample_nearest
    from seuratplot._rlayer import cairo_circle

    rng = np.random.default_rng(0)
    src = rng.integers(0, 256, size=(7, 9, 4), dtype=np.uint8)
    src[..., 3] = 255
    same, x0, y0 = resample_bilinear(src, 3, 5, 9, 7)
    assert (x0, y0) == (3, 5) and np.array_equal(same, src), "an image drawn at its own size is unchanged"
    flat = np.full((4, 4, 4), 200, dtype=np.uint8)
    grown, _, _ = resample_bilinear(flat, 0, 0, 10, 10)
    assert np.all(grown == 200)
    sharp, _, _ = resample_nearest(src, 0, 0, 27, 21)
    smooth, _, _ = resample_bilinear(src, 0, 0, 27, 21)
    assert len(np.unique(smooth[..., 0])) > len(np.unique(sharp[..., 0])), "smoothing mixes neighbouring pixels"

    for radius in (1.5, 4.6, 12.0):
        ring = cairo_circle(radius).vertices[:-1]
        assert np.allclose(np.hypot(*ring.T), radius, atol=0.11), "the outline stays within a tenth of a pixel of the circle"
    assert len(cairo_circle(1.5).vertices) < len(cairo_circle(12.0).vertices)
