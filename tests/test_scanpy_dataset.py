"""Every plot on a dataset that ships with scanpy, to check a typical scanpy object works."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from matplotlib.figure import Figure

import seuratplot as srt

sc = pytest.importorskip("scanpy")

GENES = ["CD79A", "MS4A1", "LYZ", "NKG7", "CST3", "CD3E"]


@pytest.fixture(scope="module")
def pbmc():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return sc.datasets.pbmc68k_reduced()


CALLS = {
    "dim_plot": lambda a: srt.dim_plot(a, label=True),
    "dim_plot_labels": lambda a: srt.dim_plot(a, group_by="bulk_labels", label=True, label_box=True),
    "dim_plot_pca": lambda a: srt.dim_plot(a, reduction="pca", dims=(1, 3), group_by="phase"),
    "dim_plot_split": lambda a: srt.dim_plot(a, split_by="phase"),
    "dim_plot_two_groupings": lambda a: srt.dim_plot(a, group_by=["louvain", "phase"]),
    "feature_plot": lambda a: srt.feature_plot(a, "MS4A1"),
    "feature_plot_obs": lambda a: srt.feature_plot(a, "n_counts", max_cutoff="q95", order=True),
    "feature_plot_several": lambda a: srt.feature_plot(a, GENES[:4]),
    "feature_plot_split": lambda a: srt.feature_plot(a, GENES[:2], split_by="phase"),
    "feature_plot_blend": lambda a: srt.feature_plot(a, ["CD79A", "MS4A1"], blend=True),
    "feature_scatter": lambda a: srt.feature_scatter(a, "n_counts", "n_genes"),
    "feature_scatter_split": lambda a: srt.feature_scatter(a, "CD79A", "MS4A1", split_by="phase"),
    "elbow_plot": lambda a: srt.elbow_plot(a),
    "dot_plot": lambda a: srt.rotated_axis(srt.dot_plot(a, GENES, group_by="bulk_labels")),
    "dot_plot_split": lambda a: srt.dot_plot(a, GENES[:3], split_by="phase", cols=["blue", "red", "green3"]),
    "vln_plot": lambda a: srt.vln_plot(a, "LYZ", group_by="bulk_labels"),
    "vln_plot_several": lambda a: srt.vln_plot(a, GENES[:3], pt_size=0),
    "vln_plot_split": lambda a: srt.vln_plot(a, "LYZ", split_by="phase", idents=["0", "1", "2"]),
    "vln_plot_stack": lambda a: srt.vln_plot(a, GENES, stack=True, flip=True, group_by="bulk_labels"),
    "ridge_plot": lambda a: srt.ridge_plot(a, "LYZ"),
    "ridge_plot_several": lambda a: srt.ridge_plot(a, GENES[:2], ncol=2),
    "do_heatmap": lambda a: srt.do_heatmap(a, GENES),
    "do_heatmap_labels": lambda a: srt.do_heatmap(a, GENES, group_by="bulk_labels", size=3),
}


@pytest.mark.parametrize("name", sorted(CALLS))
def test_plot_renders(name, pbmc, tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fig = CALLS[name](pbmc)
    assert isinstance(fig, Figure)
    for ext in ("png", "pdf"):
        out = tmp_path / f"{name}.{ext}"
        fig.savefig(out, dpi=72)
        assert out.stat().st_size > 2000


def test_expression_comes_from_raw(pbmc):
    # ``X`` of this object is scaled and has negative values. Seurat's plots show the
    # log-normalised values, which scanpy keeps in ``raw``.
    fig = srt.feature_plot(pbmc, "LYZ")
    limits = fig.axes[0].get_axes_locator().guides[0].limits
    assert limits[0] == 0.0
    column = np.asarray(pbmc.raw[:, "LYZ"].X.todense()).ravel()
    assert limits[1] == pytest.approx(float(column.max()))


def test_default_grouping_and_colours(pbmc):
    fig = srt.dim_plot(pbmc)
    keys = fig.axes[0].get_axes_locator().guides[0].keys
    assert [k.label for k in keys] == list(pbmc.obs["louvain"].cat.categories)
    assert [k.color for k in keys] == srt.hue_pal(11), "scanpy's stored colours are not used"
