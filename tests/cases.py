"""Plot calls shared by the test suite and the validation scripts.

Each entry mirrors one call in ``validation/r/reference_small.R``.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import seuratplot as srt

GENES = ["MS4A1", "CD79A", "LYZ", "CST3", "NKG7", "PPBP"]
HEAT = ["MS4A1", "CD79A", "LYZ", "CST3", "NKG7", "PPBP", "S100A8", "GNLY"]


# pandas before 3.0 parses decimal text with a fast routine that can be off in the last
# bit. The reference numbers are compared bit for bit, so ask for the exact parser there.
_EXACT = {"float_precision": "round_trip"} if int(pd.__version__.split(".")[0]) < 3 else {}


def read_exact(source, **kwargs) -> pd.DataFrame:
    """Read a CSV file with every number parsed to the nearest double."""
    return pd.read_csv(source, **_EXACT, **kwargs)


def load_small(object_dir: str | Path) -> ad.AnnData:
    """Build the AnnData twin of the small reference object from its exported files."""
    object_dir = Path(object_dir)
    with gzip.open(object_dir / "data.csv.gz", "rt") as fh:
        data = read_exact(fh, index_col=0)
    meta = read_exact(object_dir / "meta.csv", index_col=0).loc[data.columns]
    levels = json.load(open(object_dir / "levels.json"))
    for col, lv in levels.items():
        meta[col] = pd.Categorical(meta[col].astype(str), categories=[str(v) for v in lv])
    adata = ad.AnnData(X=data.T.to_numpy(dtype=float), obs=meta, var=pd.DataFrame(index=data.index.astype(str)))
    for name in ("pca", "tsne", "umap"):
        emb = read_exact(object_dir / f"emb_{name}.csv", index_col=0).loc[data.columns]
        adata.obsm[f"X_{name}"] = emb.to_numpy(dtype=float)
    stdev = read_exact(object_dir / "pca_stdev.csv")["stdev"].to_numpy()
    adata.uns["pca"] = {"variance": stdev**2}
    with gzip.open(object_dir / "scale_data.csv.gz", "rt") as fh:
        scale = read_exact(fh, index_col=0)
    adata.uns["scale_data_features"] = list(scale.index.astype(str))
    adata.obsm["scale_data"] = scale[data.columns].T.to_numpy(dtype=float)
    adata.obs["seurat_clusters"] = adata.obs["cluster"]
    return adata


def small_cases(a: ad.AnnData) -> dict:
    """Return the plot calls of the small reference set, keyed by reference name."""
    hl = list(a.obs_names[np.asarray(a.obs["cluster"] == "1")])
    w, h = 5, 4
    return {
        "dimplot_default": lambda: srt.dim_plot(a, figsize=(w, h)),
        "dimplot_group_label": lambda: srt.dim_plot(a, reduction="tsne", group_by="stage", label=True, figsize=(w, h)),
        "dimplot_labelbox": lambda: srt.no_legend(srt.dim_plot(a, reduction="pca", label=True, label_box=True, figsize=(4, 4))),
        "dimplot_highlight": lambda: srt.dim_plot(a, cells_highlight=hl, pt_size=0.5, figsize=(w, h)),
        "dimplot_order_cols": lambda: srt.dim_plot(a, order=["2"], cols=["grey80", "orange", "purple"], figsize=(w, h)),
        "dimplot_shuffle": lambda: srt.dim_plot(a, shuffle=True, seed=3, figsize=(w, h)),
        "dimplot_alpha": lambda: srt.dim_plot(a, alpha=0.6, pt_size=2, figsize=(w, h)),
        "featureplot_default": lambda: srt.feature_plot(a, "MS4A1", figsize=(w, h)),
        "featureplot_cutoff": lambda: srt.feature_plot(
            a, "LYZ", order=True, min_cutoff="q10", max_cutoff=5, reduction="tsne", figsize=(w, h)
        ),
        "featureplot_meta": lambda: srt.feature_plot(a, "nCount_RNA", cols=["grey90", "darkgreen"], label=True, figsize=(w, h)),
        "featurescatter_default": lambda: srt.feature_scatter(a, "MS4A1", "CD79A", figsize=(w, h)),
        "featurescatter_group": lambda: srt.feature_scatter(
            a, "nCount_RNA", "nFeature_RNA", group_by="stage", pt_size=2, figsize=(w, h)
        ),
        "elbowplot_default": lambda: srt.elbow_plot(a, figsize=(w, h)),
        "elbowplot_10": lambda: srt.elbow_plot(a, ndims=10, figsize=(4, 3)),
        "dotplot_default": lambda: srt.dot_plot(a, GENES, figsize=(6, 3.5)),
        "dotplot_rotated": lambda: srt.rotated_axis(
            srt.dot_plot(a, GENES, group_by="stage", cols=["grey90", "firebrick"], dot_scale=8, figsize=(6, 3.5))
        ),
        "dotplot_cluster_noscale": lambda: srt.dot_plot(
            a, GENES, cluster_idents=True, scale=False, dot_min=0.2, figsize=(6, 3.5)
        ),
        "dotplot_split": lambda: srt.dot_plot(a, GENES, split_by="batch", cols=["blue", "red"], figsize=(6, 4)),
        "dotplot_grouped": lambda: srt.dot_plot(
            a, {"B": ["MS4A1", "CD79A"], "Myeloid": ["LYZ", "CST3"], "Other": "NKG7"}, cols="RdBu", figsize=(7, 3.5)
        ),
        "vlnplot_default": lambda: srt.vln_plot(a, "LYZ", figsize=(w, h)),
        "vlnplot_meta_sort": lambda: srt.vln_plot(
            a, "nCount_RNA", group_by="stage", pt_size=0, sort=True, cols=["gold", "tomato", "steelblue"], figsize=(w, h)
        ),
        "vlnplot_log": lambda: srt.no_legend(srt.vln_plot(a, "nFeature_RNA", log=True, adjust=0.5, figsize=(4, 4))),
        "vlnplot_split": lambda: srt.vln_plot(a, "LYZ", split_by="batch", figsize=(w, h)),
        "vlnplot_splitplot": lambda: srt.vln_plot(a, "CST3", split_by="batch", split_plot=True, pt_size=0, figsize=(w, h)),
        "ridgeplot_default": lambda: srt.ridge_plot(a, "LYZ", figsize=(w, h)),
        "ridgeplot_log": lambda: srt.ridge_plot(a, "nCount_RNA", group_by="stage", log=True, sort=True, figsize=(w, h)),
        "doheatmap_default": lambda: srt.do_heatmap(a, HEAT, figsize=(6, 4)),
        "doheatmap_options": lambda: srt.do_heatmap(
            a,
            HEAT,
            group_by="stage",
            group_colors=["gold", "tomato", "steelblue"],
            size=4,
            angle=0,
            hjust=0.5,
            disp_min=-1.5,
            disp_max=2,
            lines_width=2,
            figsize=(6, 4),
        ),
        "doheatmap_data_nobar": lambda: srt.do_heatmap(a, HEAT[:5], slot="data", group_bar=False, figsize=(5, 3)),
        "featureplot_multi": lambda: srt.feature_plot(a, ["MS4A1", "LYZ", "CST3"], figsize=(7, 6)),
        "featureplot_split": lambda: srt.feature_plot(a, ["MS4A1", "LYZ"], split_by="batch", figsize=(6, 5.5)),
        "featureplot_blend": lambda: srt.feature_plot(a, ["MS4A1", "LYZ"], blend=True, figsize=(12, 3.5)),
        "dimplot_split": lambda: srt.dim_plot(a, split_by="batch", label=True, figsize=(7, 4)),
        "dimplot_multi_group": lambda: srt.dim_plot(a, group_by=["cluster", "stage"], figsize=(9, 4)),
        "featurescatter_split": lambda: srt.feature_scatter(a, "MS4A1", "CD79A", split_by="batch", figsize=(7, 4)),
        "vlnplot_multi": lambda: srt.vln_plot(a, ["LYZ", "CST3", "MS4A1"], pt_size=0, figsize=(8, 3.5)),
        "ridgeplot_multi": lambda: srt.ridge_plot(a, ["LYZ", "CST3"], ncol=2, figsize=(8, 3.5)),
        "vlnplot_stack": lambda: srt.vln_plot(a, ["LYZ", "CST3", "MS4A1", "NKG7"], stack=True, figsize=(6, 3.5)),
        "vlnplot_stack_flip": lambda: srt.vln_plot(
            a, ["LYZ", "CST3", "MS4A1"], stack=True, flip=True, fill_by="ident", group_by="stage", figsize=(4.5, 5)
        ),
        "vlnplot_stack_split": lambda: srt.vln_plot(a, ["LYZ", "CST3"], stack=True, flip=True, split_by="batch", figsize=(5, 4)),
        "vlnplot_raster": lambda: srt.vln_plot(a, "LYZ", raster=True, figsize=(5, 4)),
        "dimplot_repel": lambda: srt.dim_plot(a, label=True, repel=True, seed=42, figsize=(5, 4)),
    }
