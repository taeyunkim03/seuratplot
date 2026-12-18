"""Heatmaps, multi-panel layouts and blended feature plots, tested without an R figure."""

from __future__ import annotations

import json
import warnings

import numpy as np
import pytest
from conftest import DATA, PROFILES, use_profile
from matplotlib.figure import Figure
from scipy import sparse
from test_api import make_adata

import seuratplot as srt
from seuratplot._blend import blend_matrix
from seuratplot._ggplot import PlotNode, node_of
from seuratplot._guides import Colorbar, Legend
from seuratplot._heatmap import purple_and_yellow, scale_rows
from seuratplot._patchwork import wrap_dims
from seuratplot._rimage import resample_nearest

R = json.load(open(DATA / "r_values" / "layout.json"))
GENES = [f"gene{i}" for i in range(6)]


@pytest.fixture()
def adata():
    return make_adata()


def nodes(fig) -> list[PlotNode]:
    return [ax.get_axes_locator() for ax in fig.axes if isinstance(ax.get_axes_locator(), PlotNode)]


# ---------------------------------------------------------------- values from R
def test_grid_rule_matches_r():
    assert [list(wrap_dims(n)) for n in range(1, 21)] == R["wrap_dims"]
    assert [list(wrap_dims(n, ncol=3)) for n in range(1, 11)] == R["wrap_dims_ncol3"]


def test_heatmap_palette_matches_seurat():
    assert purple_and_yellow() == R["purple_and_yellow"]
    assert purple_and_yellow(20) == R["purple_and_yellow_20"]


@pytest.mark.parametrize(
    "key,colors,threshold,negative",
    [
        ("blend_default", ("#ff0000", "#00ff00"), 0.5, "lightgrey"),
        ("blend_options", ("darkgreen", "purple"), 0.3, "lightgrey"),
        ("blend_black", ("blue", "orange"), 0.8, "black"),
    ],
)
def test_blend_matrix_matches_seurat(key, colors, threshold, negative):
    mine = blend_matrix(10, threshold, colors, negative)
    # R stores the matrix column by column and adds an opaque alpha.
    assert [c + "FF" for c in mine.T.ravel()] == R[key]


@pytest.mark.parametrize("profile", PROFILES)
def test_scaling_is_bit_identical_to_seurat(profile, small_objects):
    use_profile(profile)
    a = small_objects[profile]
    names = list(a.uns["scale_data_features"])
    want = np.asarray(a.obsm["scale_data"])
    index = [a.var_names.get_loc(g) for g in names]
    assert np.array_equal(scale_rows(a.X, index), want)
    assert np.array_equal(scale_rows(sparse.csr_matrix(a.X), index), want)


# ---------------------------------------------------------------- image scaling
def test_cells_keep_their_colour_when_enlarged():
    src = np.zeros((2, 3, 4), dtype=np.uint8)
    src[..., 3] = 255
    src[0, :, 0] = [10, 20, 30]
    src[1, :, 0] = [40, 50, 60]
    out, px, py = resample_nearest(src, 4.0, 2.0, 30.0, 20.0)
    assert (px, py) == (4, 2)
    assert out.shape == (20, 30, 4)
    assert np.all(out[..., 3] == 255)
    assert sorted(set(out[..., 0].ravel())) == [10, 20, 30, 40, 50, 60]
    assert np.all(out[:10, :10, 0] == 10) and np.all(out[10:, 20:, 0] == 60)


def test_partly_covered_pixels_are_blended():
    src = np.full((1, 1, 4), 255, dtype=np.uint8)
    out, px, py = resample_nearest(src, 0.5, 0.25, 2.0, 1.0)
    assert (px, py) == (0, 0)
    assert out.shape == (2, 3, 4)
    alpha = out[..., 3].astype(int)
    assert abs(alpha[0, 1] - 191) <= 1, "three quarters of the pixel are covered"
    assert abs(alpha[0, 0] - 95) <= 1 and abs(alpha[1, 0] - 31) <= 1


def test_shrinking_picks_cells_without_mixing():
    rng = np.random.default_rng(1)
    src = rng.integers(0, 255, size=(4, 1000, 4), dtype=np.uint8)
    src[..., 3] = 255
    out, _, _ = resample_nearest(src, 0.0, 0.0, 100.0, 4.0)
    assert out.shape == (4, 100, 4)
    for r in range(4):
        cols = {tuple(c) for c in src[r, :, :3]}
        assert all(tuple(c) in cols for c in out[r, :, :3])


# ---------------------------------------------------------------- heatmap
def test_heatmap_structure(adata):
    fig = srt.do_heatmap(adata, GENES)
    assert isinstance(fig, Figure)
    node = node_of(fig)
    layer = node.layers[0]
    gap = int(np.ceil(adata.n_obs * 0.0025))
    assert layer.image.shape == (6, adata.n_obs + 4 * gap, 4)
    assert layer.bar.shape == (1, adata.n_obs + 4 * gap, 4)
    assert [text for text, _ in layer.labels] == ["0", "1", "2", "3"]
    kinds = {type(g) for g in node.guides}
    assert kinds == {Colorbar, Legend}
    # The gene given first is the top row and the last tick label.
    assert list(node.ax.yaxis.get_major_formatter().seq) == GENES[::-1]
    # White columns separate the groups.
    first = int((adata.obs["leiden"] == "0").sum())
    assert np.all(layer.image[:, first : first + gap, :3] == 255)


def test_heatmap_groups_are_in_level_order(adata):
    layer = node_of(srt.do_heatmap(adata, GENES, draw_lines=False, slot="data")).layers[0]
    order = np.argsort(adata.obs["leiden"].cat.codes.to_numpy(), kind="stable")
    values = np.clip(np.asarray(adata.X)[order].T, -2.5, 6)
    low = np.unravel_index(int(np.argmin(values)), values.shape)
    high = np.unravel_index(int(np.argmax(values)), values.shape)
    assert tuple(layer.image[low][:3]) == (255, 0, 255)
    assert tuple(layer.image[high][:3]) == (255, 255, 0)


def test_scaling_follows_the_seurat_version(adata):
    older = scale_rows(adata.X, [0, 1], by_sum_of_squares=False)
    newer = scale_rows(adata.X, [0, 1], by_sum_of_squares=True)
    assert np.allclose(older, newer, atol=1e-12)
    assert np.allclose(older.mean(axis=0), 0, atol=1e-12) and np.allclose(older.std(axis=0, ddof=1), 1)
    flat = adata.copy()
    flat.X[:, 0] = 0
    assert np.all(scale_rows(flat.X, [0], by_sum_of_squares=False) == 0)
    assert np.all(scale_rows(flat.X, [0], by_sum_of_squares=True) == 0)
    capped = adata.copy()
    capped.X[0, 1] = 1e6
    assert scale_rows(capped.X, [1]).max() == 10.0


def test_heatmap_options(adata):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        plain = node_of(srt.do_heatmap(adata, GENES, group_bar=False))
        assert plain.layers[0].bar is None and plain.layers[0].clip
        assert plain.ax.get_ylim() == (0.4, 6.6)
        nolabel = node_of(srt.do_heatmap(adata, GENES, label=False))
        assert nolabel.layers[0].labels == []
        colored = node_of(srt.do_heatmap(adata, GENES, group_by="batch", group_colors=["red", "blue"], lines_width=5))
        legend = next(g for g in colored.guides if isinstance(g, Legend))
        assert [k.color for k in legend.keys] == ["#FF0000", "#0000FF"]
        partly = node_of(srt.do_heatmap(adata, GENES, group_colors=["red"]))
        legend = next(g for g in partly.guides if isinstance(g, Legend))
        assert legend.keys[0].color == "#FF0000" and legend.keys[1].color == srt.hue_pal(4)[1]
        sub = node_of(srt.do_heatmap(adata, GENES[:3], cells=list(adata.obs_names[:50])))
        assert sub.layers[0].image.shape[0] == 3
    # Seurat leaves the last group out of the legend when no lines are drawn.
    quirk = node_of(srt.do_heatmap(adata, GENES, draw_lines=False))
    legend = next(g for g in quirk.guides if isinstance(g, Legend))
    assert [k.label for k in legend.keys] == ["0", "1", "2"]


def test_heatmap_limits_follow_the_display_range(adata):
    node = node_of(srt.do_heatmap(adata, GENES, disp_min=-1, disp_max=1))
    bar = next(g for g in node.guides if isinstance(g, Colorbar))
    assert bar.limits == (-1.0, 1.0)
    raw = node_of(srt.do_heatmap(adata, GENES, slot="data"))
    bar = next(g for g in raw.guides if isinstance(g, Colorbar))
    assert bar.limits[0] == 0.0 and bar.limits[1] <= 6.0


def test_heatmap_messages(adata):
    with pytest.warns(UserWarning, match="omitted"):
        srt.do_heatmap(adata, ["gene0", "nope"])
    with pytest.raises(ValueError, match="None of the requested"):
        srt.do_heatmap(adata, ["nope"])
    with pytest.raises(ValueError, match="slot"):
        srt.do_heatmap(adata, GENES, slot="counts")
    with pytest.raises(ValueError, match="highly_variable"):
        srt.do_heatmap(adata)
    adata.var["highly_variable"] = [True, False, True, False, False, False]
    assert list(node_of(srt.do_heatmap(adata)).ax.yaxis.get_major_formatter().seq) == ["gene2", "gene0"]
    several = srt.do_heatmap(adata, GENES, group_by=["leiden", "batch"])
    assert len(nodes(several)) == 2
    assert len(srt.do_heatmap(adata, GENES, group_by=["leiden", "batch"], combine=False)) == 2


def test_heatmap_saves_in_every_format(adata, tmp_path):
    fig = srt.do_heatmap(adata, GENES)
    for ext in ("png", "pdf", "svg"):
        out = tmp_path / f"heat.{ext}"
        fig.savefig(out)
        assert out.stat().st_size > 1000


# ---------------------------------------------------------------- several panels
def test_feature_plot_grid_rules(adata):
    assert len(nodes(srt.feature_plot(adata, GENES[:2]))) == 2
    for count, columns in [(2, 2), (4, 2), (6, 2)]:
        fig = srt.feature_plot(adata, GENES[:count])
        assert fig.seuratplot_patchwork.ncol == columns
    fig = srt.feature_plot(adata, GENES[:3], ncol=3)
    assert (fig.seuratplot_patchwork.nrow, fig.seuratplot_patchwork.ncol) == (1, 3)
    separate = srt.feature_plot(adata, GENES[:3], combine=False)
    assert len(separate) == 3 and all(isinstance(f, Figure) for f in separate)
    assert [node_of(f).ax.get_title() for f in separate] == GENES[:3]


def test_feature_plot_scales(adata):
    own = [n.guides[0].limits for n in nodes(srt.feature_plot(adata, ["gene0", "depth"]))]
    assert own[0] != own[1]
    shared = [n.guides[0].limits for n in nodes(srt.feature_plot(adata, ["gene0", "depth"], keep_scale="all"))]
    assert shared[0] == shared[1]
    assert shared[0][1] == pytest.approx(float(adata.obs["depth"].max()))
    cut = nodes(srt.feature_plot(adata, ["gene0", "gene1"], max_cutoff=[1, "q50"]))
    assert cut[0].guides[0].limits[1] == 1.0
    with pytest.raises(ValueError, match="same number"):
        srt.feature_plot(adata, ["gene0", "gene1"], max_cutoff=[1, 2, 3])


def test_feature_plot_split_grid(adata):
    fig = srt.feature_plot(adata, ["gene0", "gene1"], split_by="batch")
    grid = fig.seuratplot_patchwork
    assert (grid.nrow, grid.ncol) == (2, 2)
    got = nodes(fig)
    assert [n.ax.get_title() for n in got] == ["a", "B", "", ""]
    assert [n.right_title for n in got] == ["", "gene0", "", "gene1"]
    assert not any(n.show_legend for n in got)
    # One colour scale per feature across the split panels.
    assert got[0].guides[0].limits == got[1].guides[0].limits
    free = nodes(srt.feature_plot(adata, ["gene0"], split_by="batch", keep_scale=None))
    assert [n.ax.get_title() for n in free] == ["a", "B"]
    counts = [len(n.ax.collections[0].get_offsets()) for n in got[:2]]
    assert sum(counts) == adata.n_obs


def test_dim_plot_split_and_groups(adata):
    fig = srt.dim_plot(adata, split_by="batch", label=True)
    node = node_of(fig)
    assert node.wrap_labels == ["a", "B"] and node.wrap_ncol == 2
    assert sum(len(ax.collections[0].get_offsets()) for ax in node.wrap_axes) == adata.n_obs
    assert len(node.layers) == 2 and [layer.panel for layer in node.layers] == [0, 1]
    stacked = node_of(srt.dim_plot(adata, split_by="leiden", ncol=2))
    assert stacked.wrap_ncol == 2 and len(stacked.wrap_axes) == 4
    both = srt.dim_plot(adata, group_by=["leiden", "batch"])
    assert [n.ax.get_title() for n in nodes(both)] == ["leiden", "batch"]
    assert len(srt.dim_plot(adata, group_by=["leiden", "batch"], combine=False)) == 2
    with pytest.raises(KeyError):
        srt.dim_plot(adata, split_by="nope")


def test_feature_scatter_split_and_groups(adata):
    node = node_of(srt.feature_scatter(adata, "gene0", "gene1", split_by="batch"))
    assert node.wrap_labels == ["a", "B"]
    both = srt.feature_scatter(adata, "gene0", "gene1", group_by=["leiden", "batch"])
    assert both.seuratplot_patchwork.ncol == 2
    assert len(srt.feature_scatter(adata, "gene0", "gene1", group_by=["leiden", "batch"], combine=False)) == 2


def test_panels_do_not_overlap(adata, tmp_path):
    figs = [
        srt.feature_plot(adata, GENES[:4]),
        srt.feature_plot(adata, GENES[:2], split_by="batch"),
        srt.dim_plot(adata, split_by="leiden", ncol=2),
        srt.vln_plot(adata, GENES[:3], pt_size=0),
        srt.feature_plot(adata, GENES[:2], blend=True),
    ]
    for i, fig in enumerate(figs):
        fig.savefig(tmp_path / f"grid{i}.png")
        boxes = [ax.get_window_extent() for ax in fig.axes]
        for a in range(len(boxes)):
            for b in range(a + 1, len(boxes)):
                x_overlap = min(boxes[a].x1, boxes[b].x1) - max(boxes[a].x0, boxes[b].x0)
                y_overlap = min(boxes[a].y1, boxes[b].y1) - max(boxes[a].y0, boxes[b].y0)
                assert x_overlap < 0.5 or y_overlap < 0.5, "two panels overlap"
        width, height = fig.get_size_inches() * fig.dpi
        assert all(b.x0 >= 0 and b.y0 >= 0 and b.x1 <= width and b.y1 <= height for b in boxes)


# ---------------------------------------------------------------- blend
def test_blend_panels(adata):
    fig = srt.feature_plot(adata, ["gene0", "gene1"], blend=True)
    got = nodes(fig)
    assert [n.ax.get_title() for n in got] == ["gene0", "gene1", "gene0_gene1", "Color threshold: 0.5"]
    assert fig.seuratplot_patchwork.ncol == 4
    assert got[3].layers[0].image.shape == (10, 10, 4)
    matrix = blend_matrix(10, 0.5, ("#ff0000", "#00ff00"), "lightgrey")
    key = got[3].layers[0].image
    # Bottom left is the colour of cells with neither feature, top right the colour of both.
    assert tuple(key[9, 0, :3]) == tuple(int(matrix[0, 0][i : i + 2], 16) for i in (1, 3, 5))
    assert tuple(key[0, 9, :3]) == tuple(int(matrix[9, 9][i : i + 2], 16) for i in (1, 3, 5))
    # Seurat 5 shows each feature as off or on, so a single feature panel has two colours.
    faces = {tuple(np.round(c, 3)) for c in got[0].ax.collections[0].get_facecolors()}
    assert len(faces) == 2
    srt.set_profile(seurat="4.4.0", ggplot2="3.5.2")
    older = nodes(srt.feature_plot(adata, ["gene0", "gene1"], blend=True))
    faces = {tuple(np.round(c, 3)) for c in older[0].ax.collections[0].get_facecolors()}
    assert len(faces) == 3


def test_blend_messages(adata):
    with pytest.raises(ValueError, match="two features"):
        srt.feature_plot(adata, ["gene0"], blend=True)
    with pytest.raises(NotImplementedError):
        srt.feature_plot(adata, ["gene0", "gene1"], blend=True, split_by="batch")
    with pytest.raises(ValueError, match="between 0 and 1"):
        srt.feature_plot(adata, ["gene0", "gene1"], blend=True, blend_threshold=2)
    assert len(srt.feature_plot(adata, ["gene0", "gene1"], blend=True, combine=False)) == 4


def test_version_rules_for_layout():
    assert srt.Profile(seurat=(5, 5, 1), ggplot2=(3, 5, 2)).blank_ticks_take_room
    assert not srt.Profile(seurat=(5, 5, 1), ggplot2=(4, 0, 5)).blank_ticks_take_room
    assert srt.Profile(seurat=(5, 5, 1), ggplot2=(3, 5, 2)).jitter_seed_at_build
    assert not srt.Profile(seurat=(5, 5, 1), ggplot2=(3, 4, 4)).jitter_seed_at_build
    assert srt.Profile(seurat=(4, 4, 0), ggplot2=(3, 5, 2)).feature_bins_follow_colors
    assert not srt.Profile(seurat=(5, 0, 0), ggplot2=(3, 5, 2)).feature_bins_follow_colors


# ---------------------------------------------------------------- stacked violins
def test_number_text_matches_r():
    from seuratplot._stack import as_character

    want = json.load(open(DATA / "r_values" / "as_character.json"))
    assert [as_character(x) for x in want["x"]] == want["s"]


def test_stacked_axis_labels_one_break():
    from seuratplot._stack import sparse_labels

    breaks, labels = sparse_labels(-3.4e-5, 5.25)
    assert breaks == [0.0, 1.0, 2.0, 3.0, 4.0, 5.0] and labels == ["", "", "", "", "4", ""]
    # The label is chosen before breaks outside the axis are dropped.
    breaks, labels = sparse_labels(0.3, 9.7)
    assert breaks == [2.5, 5.0, 7.5] and labels == ["", "", "7.5"]


def test_stacked_violin_structure(adata):
    fig = srt.vln_plot(adata, GENES[:4], stack=True)
    node = node_of(fig)
    assert node.wrap_labels == GENES[:4] and node.wrap_ncol == 4
    assert (node.wrap_strip, node.wrap_free, node.panel_border) == ("turned", "x", True)
    assert len(node.wrap_axes) == 4
    assert [k.label for k in node.guides[0].keys] == GENES[:4]
    assert node.ax.get_xlabel() == "Expression Level" and node.ax.get_ylabel() == "Identity"
    for panel in node.wrap_axes:
        assert len(panel.patches) == 4, "one violin per group"
        shown = [s for s in panel.xaxis.get_major_formatter().seq if s]
        assert len(shown) <= 1
        assert list(panel.yaxis.get_major_formatter().seq) == ["0", "1", "2", "3"]
    limits = {panel.get_xlim() for panel in node.wrap_axes}
    assert len(limits) > 1, "every feature has its own value axis"
    same = node_of(srt.vln_plot(adata, GENES[:4], stack=True, same_y_lims=True))
    assert len({panel.get_xlim() for panel in same.wrap_axes}) == 1
    assert set(srt.plot_data(fig).columns) == {"feature", "ident", "expression", "violinwidth"}


def test_stacked_violin_flip_and_fill(adata):
    node = node_of(srt.vln_plot(adata, GENES[:3], stack=True, flip=True, fill_by="ident"))
    assert (node.wrap_strip, node.wrap_free, node.wrap_ncol) == ("right", "y", 1)
    assert node.x_text_angle == 45.0
    assert node.ax.get_xlabel() == "Identity" and node.ax.get_ylabel() == "Expression Level"
    assert [k.label for k in node.guides[0].keys] == ["0", "1", "2", "3"]
    assert [k.fill for k in node.guides[0].keys] == srt.hue_pal(4)
    # Violins stand upright, so they are taller than wide in data units.
    verts = node.wrap_axes[0].patches[0].get_xy()
    assert np.ptp(verts[:, 0]) <= 0.9 + 1e-9
    picked = node_of(srt.vln_plot(adata, GENES[:3], stack=True, idents=["1", "3"], cols=["red", "blue"], fill_by="ident"))
    assert [k.label for k in picked.guides[0].keys] == ["1", "3"]
    assert [k.fill for k in picked.guides[0].keys] == ["#FF0000", "#0000FF"]


def test_stacked_violin_messages(adata):
    for extra in ({"sort": True}, {"log": True}):
        with pytest.raises(NotImplementedError):
            srt.vln_plot(adata, GENES[:2], stack=True, **extra)
    with pytest.raises(ValueError, match="fill_by"):
        srt.vln_plot(adata, GENES[:2], stack=True, fill_by="batch")
    with pytest.raises(ValueError, match="Insufficient"):
        srt.vln_plot(adata, GENES[:3], stack=True, cols=["red"])
    with pytest.warns(UserWarning, match="ncol"):
        srt.vln_plot(adata, GENES[:2], stack=True, ncol=2)
    with pytest.warns(UserWarning, match="stack is ignored"):
        fig = srt.vln_plot(adata, "gene0", stack=True)
    assert node_of(fig).wrap_labels is None


def test_stacked_violin_split(adata, tmp_path):
    fig = srt.vln_plot(adata, GENES[:3], stack=True, flip=True, split_by="batch")
    side = node_of(fig)
    assert [k.label for k in side.guides[0].keys] == ["a", "B"]
    assert [k.fill for k in side.guides[0].keys][0] == srt.hue_pal(4)[0]
    for panel in side.wrap_axes:
        assert len(panel.patches) == 8, "two violins per group"
        widths = [np.ptp(patch.get_xy()[:, 0]) for patch in panel.patches]
        assert max(widths) <= 0.45 + 1e-9, "side by side violins share the room of one group"
    data = srt.plot_data(fig)
    assert set(data["split"]) == {"a", "B"} and set(data["feature"]) == set(GENES[:3])

    lying = node_of(srt.vln_plot(adata, GENES[:2], stack=True, split_by="batch", cols=["red", "blue"]))
    assert [k.fill for k in lying.guides[0].keys] == ["#FF0000", "#0000FF"]
    assert np.ptp(lying.wrap_axes[0].patches[0].get_xy()[:, 1]) <= 0.45 + 1e-9

    halves = node_of(srt.vln_plot(adata, GENES[:2], stack=True, flip=True, split_by="batch", split_plot=True))
    for patch in halves.wrap_axes[0].patches:
        x = patch.get_xy()[:, 0]
        centre = round(float(np.median(x)))
        assert x.max() <= centre + 1e-9 or x.min() >= centre - 1e-9, "a half violin stays on one side of its group"

    mixed = node_of(srt.vln_plot(adata, GENES[:2], stack=True, split_by="batch", cols="interaction", idents=["0", "2"]))
    assert [k.label for k in mixed.guides[0].keys] == ["0: a", "2: a", "0: B", "2: B"]

    with pytest.raises(ValueError, match="flip=True"):
        srt.vln_plot(adata, GENES[:2], stack=True, split_by="batch", split_plot=True)
    with pytest.warns(UserWarning, match="<3 groups"):
        srt.vln_plot(adata, GENES[:2], stack=True, flip=True, split_by="leiden", group_by="batch", split_plot=True)
    for ext in ("png", "pdf"):
        srt.vln_plot(adata, GENES[:2], stack=True, split_by="batch").savefig(tmp_path / f"split.{ext}")


def test_stacked_violin_saves_in_every_format(adata, tmp_path):
    for flip in (False, True):
        fig = srt.vln_plot(adata, GENES[:3], stack=True, flip=flip)
        for ext in ("png", "pdf", "svg"):
            out = tmp_path / f"stack{flip}.{ext}"
            fig.savefig(out)
            assert out.stat().st_size > 1000
