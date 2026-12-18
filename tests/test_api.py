"""Behaviour of the public functions that does not need an R reference."""

from __future__ import annotations

import time
import warnings

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure

import seuratplot as srt
from seuratplot import _data
from seuratplot._ggplot import expand_limits, node_of
from seuratplot._profile import Profile
from seuratplot._rshape import corners
from seuratplot._scatter import auto_point_size, rasterize_points
from seuratplot._units import point_diameter, point_stroke


def make_adata(n: int = 300, seed: int = 0, groups: int = 4) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    x = rng.poisson(1.0, size=(n, 6)).astype(float)
    adata = ad.AnnData(
        X=np.log1p(x),
        obs=pd.DataFrame(index=[f"cell{i}" for i in range(n)]),
        var=pd.DataFrame(index=[f"gene{i}" for i in range(6)]),
    )
    labels = rng.integers(0, groups, n)
    adata.obs["leiden"] = pd.Categorical(labels.astype(str), categories=[str(i) for i in range(groups)])
    adata.obs["batch"] = np.where(rng.random(n) > 0.5, "a", "B")
    adata.obs["depth"] = rng.normal(1000, 100, n)
    adata.obsm["X_umap"] = rng.normal(size=(n, 2)) + labels[:, None] * 3
    adata.obsm["X_pca"] = rng.normal(size=(n, 10))
    adata.uns["pca"] = {"variance": np.linspace(9, 1, 10)}
    return adata


@pytest.fixture()
def adata():
    return make_adata()


def test_every_plot_returns_a_figure(adata, tmp_path):
    figs = [
        srt.dim_plot(adata),
        srt.dim_plot(adata, group_by="batch", label=True, label_box=True, pt_size=2, alpha=0.5),
        srt.feature_plot(adata, "gene1"),
        srt.feature_plot(adata, "depth", order=True, min_cutoff="q10", max_cutoff="q90", label=True),
        srt.feature_scatter(adata, "gene1", "gene2"),
        srt.elbow_plot(adata, ndims=10),
        srt.elbow_plot(adata, ndims=5, plot_type="cumulative_variance"),
    ]
    for i, fig in enumerate(figs):
        assert isinstance(fig, Figure)
        for ext in ("png", "pdf", "svg"):
            out = tmp_path / f"plot{i}.{ext}"
            fig.savefig(out)
            assert out.stat().st_size > 1000


def test_seurat_names_are_aliases():
    assert srt.DimPlot is srt.dim_plot
    assert srt.FeaturePlot is srt.feature_plot
    assert srt.FeatureScatter is srt.feature_scatter
    assert srt.ElbowPlot is srt.elbow_plot
    assert srt.NoLegend is srt.no_legend


def test_default_figure_size_is_r_default(adata):
    assert tuple(srt.dim_plot(adata).get_size_inches()) == (7.0, 7.0)
    assert tuple(srt.dim_plot(adata, figsize=(5, 4)).get_size_inches()) == (5.0, 4.0)


def test_default_group_and_reduction(adata):
    fig = srt.dim_plot(adata)
    node = node_of(fig)
    assert [k.label for k in node.guides[0].keys] == ["0", "1", "2", "3"]
    assert fig.axes[0].xaxis.label.get_text() == "umap_1"
    bare = adata.copy()
    del bare.obs["leiden"]
    with pytest.raises(ValueError, match="group_by"):
        srt.dim_plot(bare)
    del bare.obsm["X_umap"]
    assert srt.dim_plot(bare, group_by="batch").axes[0].xaxis.label.get_text() == "PC_1"


def test_axis_names_follow_the_profile(adata):
    srt.set_profile(seurat="4.4.0", ggplot2="3.5.2")
    assert srt.dim_plot(adata).axes[0].xaxis.label.get_text() == "UMAP_1"
    srt.set_profile(seurat="5.5.1")
    assert srt.dim_plot(adata).axes[0].xaxis.label.get_text() == "umap_1"
    assert srt.dim_plot(adata, reduction="pca", dims=(2, 3)).axes[0].yaxis.label.get_text() == "PC_3"


def test_profile_defaults():
    old = Profile(seurat=(4, 4, 0), ggplot2=(3, 5, 2))
    new = Profile(seurat=(5, 5, 1), ggplot2=(4, 0, 5))
    assert old.dimplot_stroke() == 0.5 and new.dimplot_stroke() == pytest.approx(0.600075815011372)
    assert old.point_size() == 1.5 and new.point_size() == pytest.approx(1.5 * 14 / 11)
    assert not old.dotplot_log1p and new.dotplot_log1p
    assert Profile(seurat=(5, 1, 0), ggplot2=(4, 0, 0)).dimplot_stroke() == pytest.approx(14 / 22)
    assert srt.set_profile(seurat="6.0.1").seurat == (6, 0, 1)


def test_colours_use_the_hue_palette_and_ignore_scanpy_colours(adata):
    adata.uns["leiden_colors"] = ["#000000"] * 4
    fig = srt.dim_plot(adata)
    assert [k.color for k in node_of(fig).guides[0].keys] == srt.hue_pal(4)


def test_cols_as_list_dict_and_palette(adata):
    fig = srt.dim_plot(adata, cols=["red", "blue", "green", "black"])
    assert [k.color for k in node_of(fig).guides[0].keys] == ["#FF0000", "#0000FF", "#00FF00", "#000000"]
    fig = srt.dim_plot(adata, cols={"1": "red"})
    assert [(k.label, k.color) for k in node_of(fig).guides[0].keys] == [("1", "#FF0000")]
    fig = srt.dim_plot(adata, cols="glasbey")
    assert len(node_of(fig).guides[0].keys) == 4
    with pytest.raises(ValueError, match="Insufficient"):
        srt.dim_plot(adata, cols=["red"])


def test_factor_levels_of_plain_columns(adata):
    assert list(_data.as_factor(adata.obs["batch"]).categories) == ["a", "B"]
    assert list(_data.as_factor(pd.Series([3, 1, 2, 1])).categories) == ["1", "2", "3"]
    assert list(_data.as_factor(pd.Series([True, False])).categories) == ["FALSE", "TRUE"]


def test_missing_groups_get_the_na_colour(adata):
    adata.obs["partial"] = adata.obs["leiden"].astype(object)
    adata.obs.loc[adata.obs_names[:20], "partial"] = None
    fig = srt.dim_plot(adata, group_by="partial")
    keys = node_of(fig).guides[0].keys
    assert keys[-1].label == "NA" and keys[-1].color == "#7F7F7F"


def test_no_legend_widens_the_panel(adata):
    fig = srt.dim_plot(adata, figsize=(6, 4))
    fig.canvas.draw()
    before = fig.axes[0].get_position().width
    srt.no_legend(fig)
    fig.canvas.draw()
    assert fig.axes[0].get_position().width > before


def test_layout_follows_figure_size(adata):
    fig = srt.dim_plot(adata, figsize=(6, 4))
    fig.canvas.draw()
    first = fig.axes[0].get_window_extent().width
    fig.set_size_inches(9, 4)
    fig.canvas.draw()
    assert fig.axes[0].get_window_extent().width == pytest.approx(first + 3 * fig.dpi, abs=1.0)


def test_drawing_into_existing_axes(adata):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    out = srt.dim_plot(adata, ax=axes[0])
    srt.feature_plot(adata, "gene0", ax=axes[1])
    assert out is fig
    fig.canvas.draw()
    assert axes[0].get_position().x1 < axes[1].get_position().x0


def test_user_changes_to_labels_and_limits_are_respected(adata):
    fig = srt.dim_plot(adata, figsize=(6, 4))
    ax = fig.axes[0]
    ax.set_xlabel("first axis")
    ax.set_title("my title")
    ax.set_xlim(-100, 100)
    fig.canvas.draw()
    texts = [a.get_text() for a in node_of(fig).painter.artists if hasattr(a, "get_text")]
    assert "first axis" in texts and "my title" in texts and "-100" in texts and "100" in texts


def test_feature_plot_limits_are_whole_numbers(adata):
    fig = srt.feature_plot(adata, "gene0")
    lo, hi = fig.axes[0].get_xlim()
    x = adata.obsm["X_umap"][:, 0]
    assert (lo, hi) == pytest.approx(expand_limits(np.floor(x.min()), np.ceil(x.max())))


def test_feature_plot_colourbar_runs_from_low_at_the_bottom(adata, tmp_path):
    from PIL import Image

    fig = srt.feature_plot(adata, "gene0", figsize=(5, 4))
    fig.savefig(tmp_path / "bar.png", dpi=100)
    fig.canvas.draw()
    img = np.asarray(Image.open(tmp_path / "bar.png").convert("RGB")).astype(int)
    image = next(a for a in node_of(fig).painter.artists if type(a).__name__ == "BboxImage")
    box = image.get_window_extent()
    col = int((box.x0 + box.x1) / 2)
    low, high = sorted((box.y0, box.y1))
    top = img[int(img.shape[0] - high) + 3, col]
    bottom = img[int(img.shape[0] - low) - 3, col]
    assert top[2] > top[0] + 100, "the top of the bar should be blue"
    assert abs(int(bottom[0]) - int(bottom[2])) < 30, "the bottom of the bar should be grey"


def test_feature_errors(adata):
    with pytest.raises(KeyError):
        srt.feature_plot(adata, "not_a_gene")
    with pytest.raises(ValueError, match="keep_scale"):
        srt.feature_plot(adata, "gene0", keep_scale="panel")
    with pytest.raises(TypeError):
        srt.feature_plot(adata, "batch")


def test_expression_source_follows_scanpy(adata):
    raw = adata.copy()
    scaled = adata.copy()
    scaled.X = scaled.X - scaled.X.mean(axis=0)
    scaled.raw = raw
    assert np.allclose(_data.fetch(scaled, "gene0"), raw.X[:, 0])
    with pytest.warns(UserWarning, match="scaled"):
        _data.fetch(scaled, "gene0", use_raw=False)
    counts = adata.copy()
    counts.X = np.round(np.expm1(counts.X) * 40)
    with pytest.warns(UserWarning, match="raw counts"):
        _data.fetch(counts, "gene0")


def test_elbow_plot_checks(adata):
    with pytest.warns(UserWarning, match="only has information"):
        srt.elbow_plot(adata, ndims=50)
    with pytest.raises(ValueError):
        srt.elbow_plot(adata, plot_type="other")
    del adata.uns["pca"]
    with pytest.raises(ValueError, match="standard deviation"):
        srt.elbow_plot(adata)


def test_point_size_rules():
    assert auto_point_size(100) == 1
    assert auto_point_size(15830) == pytest.approx(0.1)
    assert auto_point_size(10, raster=True) == 1
    assert point_diameter(0.6, 0.600075815011372) == pytest.approx(2.131, abs=0.001)
    assert point_stroke(0.600075815011372) == pytest.approx(0.8505, abs=0.001)
    assert [corners(r) for r in (0.4, 1.5, 3, 7, 15, 30)] == [4, 8, 16, 32, 64, 0]


def test_raster_mode_switches_on_above_100k_cells():
    big = make_adata(100_500)
    fig = srt.dim_plot(big)
    ax = fig.axes[0]
    assert len(ax.images) == 1 and ax.images[0].get_array().shape == (512, 512, 4)
    assert not ax.collections
    fig2 = srt.dim_plot(big, raster=False)
    assert len(fig2.axes[0].collections) == 1


def test_rasterize_points_blends_overlapping_colours():
    rgba = np.array([[1, 0, 0, 1], [0, 0, 1, 1], [0, 1, 0, 0.5]], dtype=float)
    img = rasterize_points([0.5, 0.5, 0.1], [0.5, 0.5, 0.9], rgba, (11, 11), 0)
    assert tuple(img[5, 5]) == (127, 0, 127, 255)
    assert tuple(img[1, 1]) == (0, 255, 0, 127)
    assert img[:, :, 3].astype(bool).sum() == 2


def test_shuffle_is_reproducible(adata):
    a = srt.dim_plot(adata, shuffle=True, seed=3).axes[0].collections[0].get_offsets()
    b = srt.dim_plot(adata, shuffle=True, seed=3).axes[0].collections[0].get_offsets()
    c = srt.dim_plot(adata, shuffle=True, seed=4).axes[0].collections[0].get_offsets()
    assert np.array_equal(a, b) and not np.array_equal(a, c)


def test_text_rendering_modes(adata, tmp_path):
    fig = srt.dim_plot(adata, figsize=(4, 3))
    fig.savefig(tmp_path / "r.png", dpi=100)
    srt.set_text_rendering("matplotlib")
    fig.savefig(tmp_path / "mpl.png", dpi=100)
    assert (tmp_path / "r.png").read_bytes() != (tmp_path / "mpl.png").read_bytes()
    with pytest.raises(ValueError):
        srt.set_text_rendering("other")


def test_works_with_labelpin(adata):
    labelpin = pytest.importorskip("labelpin")
    fig = srt.no_legend(srt.dim_plot(adata, figsize=(6, 5)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        labels = labelpin.label_clusters(adata, groupby="leiden", basis="umap", ax=fig.axes[0], scatter=False)
    fig.canvas.draw()
    assert isinstance(labels, labelpin.ClusterLabels)
    assert len(fig.axes[0].texts) >= 4


@pytest.mark.slow
def test_half_a_million_cells_render_quickly(tmp_path):
    big = make_adata(500_000, groups=12)
    genes = list(big.var_names)
    calls = {
        "dim_plot": lambda: srt.dim_plot(big, label=True, figsize=(7, 5)),
        "dim_plot_split": lambda: srt.dim_plot(big, split_by="batch", figsize=(10, 4)),
        "feature_plot": lambda: srt.feature_plot(big, genes[:4], figsize=(10, 9)),
        "feature_scatter": lambda: srt.feature_scatter(big, genes[0], genes[1], figsize=(6, 5)),
        "vln_plot": lambda: srt.vln_plot(big, genes[0], figsize=(7, 5)),
        "vln_plot_stack": lambda: srt.vln_plot(big, genes, stack=True, figsize=(8, 5)),
        "ridge_plot": lambda: srt.ridge_plot(big, genes[0], figsize=(7, 5)),
        "dot_plot": lambda: srt.dot_plot(big, genes, figsize=(7, 5)),
        "do_heatmap": lambda: srt.do_heatmap(big, genes, figsize=(8, 4)),
    }
    for name, call in calls.items():
        start = time.time()
        fig = call()
        fig.savefig(tmp_path / f"{name}.png", dpi=100)
        plt.close("all")
        seconds = time.time() - start
        assert seconds < 60, f"{name} took {seconds:.0f} s on 500,000 cells"
