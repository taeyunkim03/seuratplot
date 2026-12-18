"""Render plots with SeuratPlot and compare each one with its R reference.

Usage: python run_parity.py <suite> <reference.h5ad> <r_reference_dir> <output_dir> [case ...]
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import json  # noqa: E402
import os  # noqa: E402

import anndata as ad  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))

from cases import read_exact  # noqa: E402
from parity import (  # noqa: E402
    compare_geometry,
    compare_images,
    figure_elements,
    figure_panel,
    parse_pdf,
    parse_svg,
    raster_panel,
)

import seuratplot as srt  # noqa: E402


def cases_easy(a, ref_dir):
    hl = list(a.obs_names[a.obs["cell_type"] == "B cells"])
    c = {
        "dimplot_default": lambda: srt.dim_plot(a, figsize=(7, 5)),
        "dimplot_label": lambda: srt.dim_plot(a, label=True, figsize=(7, 5)),
        "dimplot_celltype": lambda: srt.dim_plot(a, group_by="cell_type", figsize=(7, 5)),
        "dimplot_celltype_label_nolegend": lambda: srt.no_legend(
            srt.dim_plot(a, group_by="cell_type", label=True, figsize=(5, 5))
        ),
        "dimplot_pca": lambda: srt.dim_plot(a, reduction="pca", figsize=(7, 5)),
        "dimplot_tsne": lambda: srt.dim_plot(a, reduction="tsne", figsize=(7, 5)),
        "dimplot_highlight": lambda: srt.dim_plot(a, cells_highlight=hl, figsize=(7, 5)),
        "dimplot_cols": lambda: srt.dim_plot(a, group_by="condition", cols=["grey70", "#D55E00"], figsize=(7, 5)),
        "dimplot_ptsize2": lambda: srt.dim_plot(a, pt_size=2, figsize=(7, 5)),
        "dimplot_wide": lambda: srt.dim_plot(a, group_by="cell_type", figsize=(10, 4)),
        "dimplot_small": lambda: srt.dim_plot(a, figsize=(4, 3.5)),
        "dimplot_labelbox": lambda: srt.dim_plot(a, label=True, label_box=True, figsize=(7, 5)),
        "dimplot_order": lambda: srt.dim_plot(a, order=["3", "1"], figsize=(7, 5)),
        "featureplot_ms4a1": lambda: srt.feature_plot(a, "MS4A1", figsize=(7, 5)),
        "featureplot_lyz_order": lambda: srt.feature_plot(a, "LYZ", order=True, figsize=(7, 5)),
        "featureplot_cutoff": lambda: srt.feature_plot(a, "CD3E", min_cutoff="q10", max_cutoff="q90", figsize=(7, 5)),
        "featureplot_ncount": lambda: srt.feature_plot(a, "nCount_RNA", figsize=(7, 5)),
        "featureplot_cols": lambda: srt.feature_plot(a, "NKG7", cols=["grey90", "red3"], pt_size=1, figsize=(5, 5)),
        "featureplot_label": lambda: srt.feature_plot(a, "CD8A", label=True, figsize=(7, 5)),
        "featurescatter_genes": lambda: srt.feature_scatter(a, "MS4A1", "CD79A", figsize=(7, 5)),
        "featurescatter_meta": lambda: srt.feature_scatter(a, "nCount_RNA", "nFeature_RNA", figsize=(7, 5)),
        "featurescatter_celltype": lambda: srt.feature_scatter(
            a, "nCount_RNA", "nFeature_RNA", group_by="cell_type", figsize=(7, 5)
        ),
        "elbowplot_default": lambda: srt.elbow_plot(a, figsize=(7, 5)),
        "elbowplot_50": lambda: srt.elbow_plot(a, ndims=50, figsize=(6, 4)),
    }
    return c


def cases_easy_extra(a, ref_dir):
    meta = read_exact(ref_dir / "extra_meta.csv", index_col=0).loc[a.obs_names]
    levels = json.load(open(ref_dir / "extra_levels.json"))
    a = a.copy()
    a.obs["fine"] = pd.Categorical(meta["fine"].astype(str), categories=[str(v) for v in levels["fine"]])
    a.obs["with_na"] = meta["with_na"].astype(object).where(meta["with_na"].notna(), None)
    a.obs["letters"] = meta["letters"].astype(str)
    a.obs["seurat_clusters"] = a.obs["fine"]
    big_csv = read_exact(ref_dir / "big.csv")
    big = ad.AnnData(
        X=np.zeros((len(big_csv), 1)),
        obs=pd.DataFrame(
            {
                "cluster": pd.Categorical(
                    big_csv["cluster"].astype(str), categories=[str(i) for i in sorted(big_csv["cluster"].unique())]
                ),
                "score": big_csv["score"].to_numpy(),
            },
            index=[f"c{i + 1}" for i in range(len(big_csv))],
        ),
    )
    big.obsm["X_umap"] = big_csv[["umap_1", "umap_2"]].to_numpy()
    big.obs["seurat_clusters"] = big.obs["cluster"]
    return {
        "dimplot_fine": lambda: srt.dim_plot(a, group_by="fine", figsize=(8, 5)),
        "dimplot_fine_label": lambda: srt.no_legend(srt.dim_plot(a, group_by="fine", label=True, figsize=(6, 5))),
        "dimplot_na": lambda: srt.dim_plot(a, group_by="with_na", figsize=(7, 5)),
        "dimplot_letters": lambda: srt.dim_plot(a, group_by="letters", figsize=(7, 5)),
        "dimplot_shuffle": lambda: srt.dim_plot(a, shuffle=True, figsize=(7, 5)),
        "dimplot_alpha": lambda: srt.dim_plot(a, shuffle=True, seed=42, pt_size=1.5, alpha=0.4, figsize=(7, 5)),
        "dimplot_named_cols": lambda: srt.dim_plot(
            a, group_by="cell_type", cols={"B cells": "red", "NK cells": "blue"}, figsize=(7, 5)
        ),
        "dimplot_brewer": lambda: srt.dim_plot(a, cols="Set1", figsize=(7, 5)),
        "dimplot_polychrome": lambda: srt.dim_plot(a, cols="polychrome", figsize=(7, 5)),
        "dimplot_pca23": lambda: srt.dim_plot(a, dims=(2, 3), reduction="pca", figsize=(7, 5)),
        "dimplot_order_true": lambda: srt.dim_plot(a, order=True, figsize=(7, 5)),
        "featureplot_pc1": lambda: srt.feature_plot(a, "PC_1", figsize=(7, 5)),
        "featureplot_three_cols": lambda: srt.feature_plot(a, "LYZ", cols=["yellow", "orange", "red"], figsize=(7, 5)),
        "featureplot_alpha": lambda: srt.feature_plot(a, "GNLY", alpha=0.5, pt_size=1.2, figsize=(7, 5)),
        "featurescatter_shuffle": lambda: srt.feature_scatter(
            a, "LYZ", "CST3", shuffle=True, pt_size=0.5, cols="Dark2", group_by="condition", figsize=(7, 5)
        ),
        "featurescatter_nocor": lambda: srt.feature_scatter(a, "PC_1", "PC_2", plot_cor=False, figsize=(7, 5)),
        "elbowplot_variance": lambda: srt.elbow_plot(a, plot_type="variance", figsize=(7, 5)),
        "elbowplot_cumulative": lambda: srt.elbow_plot(a, ndims=30, plot_type="cumulative_variance", figsize=(7, 5)),
        "raster_dimplot": lambda: srt.dim_plot(big, figsize=(7, 5)),
        "raster_dimplot_pt2": lambda: srt.dim_plot(big, label=True, pt_size=2, figsize=(7, 5)),
        "raster_featureplot": lambda: srt.feature_plot(big, "score", figsize=(7, 5)),
        "bigvector_dimplot": lambda: srt.dim_plot(big, raster=False, figsize=(6, 5)),
        "raster_vlnplot": lambda: srt.vln_plot(big, "score", figsize=(7, 5)),
    }


# hcl.colors(9, "Viridis") from R
VIRIDIS9 = ["#4B0055", "#403173", "#00588B", "#007B97", "#009B95", "#00B785", "#53CC67", "#B2DC3C", "#FDE333"]
MARKERS = ["IL7R", "CCR7", "CD14", "LYZ", "MS4A1", "CD8A", "FCGR3A", "NKG7", "PPBP"]
GROUPED = {"T": ["IL7R", "CCR7", "CD8A"], "Myeloid": ["CD14", "LYZ", "FCGR3A"], "B": ["MS4A1", "CD79A"]}


def cases_medium(a, ref_dir):
    m = MARKERS
    return {
        "dotplot_default": lambda: srt.dot_plot(a, m, figsize=(8, 5)),
        "dotplot_celltype_rotated": lambda: srt.rotated_axis(srt.dot_plot(a, m, group_by="cell_type", figsize=(8, 5))),
        "dotplot_cols": lambda: srt.dot_plot(a, m, cols=["lightgrey", "red"], dot_scale=8, figsize=(8, 5)),
        "dotplot_noscale": lambda: srt.dot_plot(a, m, scale=False, figsize=(8, 5)),
        "dotplot_limits": lambda: srt.dot_plot(a, m, col_min=-1, col_max=1, scale_min=0, scale_max=100, figsize=(8, 5)),
        "dotplot_dotmin": lambda: srt.dot_plot(a, m, dot_min=0.1, figsize=(8, 5)),
        "dotplot_cluster": lambda: srt.dot_plot(a, m, cluster_idents=True, figsize=(8, 5)),
        "dotplot_brewer": lambda: srt.dot_plot(a, m, cols="RdBu", figsize=(8, 5)),
        "dotplot_scaleby_size": lambda: srt.dot_plot(a, m, scale_by="size", figsize=(8, 5)),
        "dotplot_idents": lambda: srt.dot_plot(a, m, idents=["0", "1", "2", "3"], figsize=(7, 4)),
        "dotplot_split": lambda: srt.dot_plot(
            a, m, group_by="cell_type", split_by="condition", cols=["blue", "red"], figsize=(8, 6)
        ),
        "dotplot_grouped": lambda: srt.dot_plot(a, GROUPED, group_by="cell_type", figsize=(9, 5)),
        "dotplot_few": lambda: srt.dot_plot(a, m[:3], figsize=(5, 5)),
        "vlnplot_default": lambda: srt.vln_plot(a, "MS4A1", figsize=(7, 5)),
        "vlnplot_nopts": lambda: srt.vln_plot(a, "LYZ", pt_size=0, figsize=(7, 5)),
        "vlnplot_celltype": lambda: srt.vln_plot(a, "LYZ", group_by="cell_type", figsize=(7, 5)),
        "vlnplot_meta": lambda: srt.vln_plot(a, "nCount_RNA", pt_size=0.5, figsize=(7, 5)),
        "vlnplot_log": lambda: srt.vln_plot(a, "nFeature_RNA", log=True, pt_size=0, figsize=(7, 5)),
        "vlnplot_cols": lambda: srt.vln_plot(
            a, "NKG7", cols=["grey70", "#D55E00"], group_by="condition", pt_size=1, figsize=(4, 5)
        ),
        "vlnplot_ymax_adjust": lambda: srt.vln_plot(a, "CD3E", y_max=6, adjust=2, pt_size=0, figsize=(7, 5)),
        "vlnplot_sort": lambda: srt.vln_plot(a, "LYZ", sort=True, pt_size=0, figsize=(7, 5)),
        # Seurat 4 has no alpha argument here, so its reference was made without one.
        "vlnplot_idents": lambda: srt.vln_plot(
            a,
            "LYZ",
            idents=["0", "1", "2"],
            pt_size=0.2,
            alpha=0.5 if srt.get_profile().seurat >= (5, 0, 0) else 1,
            figsize=(5, 4),
        ),
        "vlnplot_nolegend": lambda: srt.no_legend(srt.vln_plot(a, "LYZ", pt_size=0, figsize=(6, 4))),
        "vlnplot_split": lambda: srt.vln_plot(a, "LYZ", group_by="cell_type", split_by="condition", pt_size=0, figsize=(7, 5)),
        "vlnplot_splitplot": lambda: srt.vln_plot(
            a, "LYZ", group_by="cell_type", split_by="condition", split_plot=True, pt_size=0, figsize=(7, 5)
        ),
        "vlnplot_split_pts": lambda: srt.vln_plot(a, "LYZ", group_by="cell_type", split_by="condition", figsize=(7, 5)),
        "ridgeplot_default": lambda: srt.ridge_plot(a, "LYZ", figsize=(7, 5)),
        "ridgeplot_celltype": lambda: srt.ridge_plot(a, "MS4A1", group_by="cell_type", figsize=(7, 5)),
        "ridgeplot_meta_cols": lambda: srt.ridge_plot(a, "nFeature_RNA", cols=VIRIDIS9, figsize=(7, 5)),
        "ridgeplot_sort_ymax": lambda: srt.ridge_plot(a, "NKG7", sort=True, y_max=5, figsize=(7, 5)),
        "ridgeplot_log": lambda: srt.ridge_plot(a, "nCount_RNA", log=True, figsize=(7, 5)),
        "ridgeplot_idents_nolegend": lambda: srt.no_legend(srt.ridge_plot(a, "CD3E", idents=["0", "1", "2"], figsize=(5, 4))),
    }


def cases_hard(a, ref_dir):
    genes = (ref_dir / "heatmap_genes.txt").read_text().split()
    heat = {}
    scaled_by = os.environ.get("SEURATPLOT_SCALED_BY")
    if scaled_by:
        # The object was scaled by another Seurat version than the one that drew the reference.
        # Scale with that version's arithmetic and hand the result over as a layer.
        from seuratplot._heatmap import scale_rows

        cols = [a.var_names.get_loc(g) for g in genes]
        full = np.full(a.shape, np.nan)
        full[:, cols] = scale_rows(a.X, cols, by_sum_of_squares=tuple(int(v) for v in scaled_by.split(".")) >= (6, 0, 0))
        a.layers["scale.data"] = full
        heat = {"layer": "scale.data"}
    return {
        "doheatmap_default": lambda: srt.do_heatmap(a, genes, **heat, figsize=(8, 5)),
        "doheatmap_celltype": lambda: srt.do_heatmap(a, genes, group_by="cell_type", **heat, figsize=(9, 6)),
        "doheatmap_nolabel": lambda: srt.do_heatmap(a, genes, label=False, **heat, figsize=(8, 5)),
        "doheatmap_nobar": lambda: srt.do_heatmap(a, genes, group_bar=False, **heat, figsize=(8, 5)),
        "doheatmap_nolines": lambda: srt.do_heatmap(a, genes, draw_lines=False, size=4, angle=90, **heat, figsize=(8, 5)),
        "doheatmap_data": lambda: srt.do_heatmap(a, genes, slot="data", disp_max=4, figsize=(8, 5)),
        "doheatmap_options": lambda: srt.do_heatmap(
            a,
            genes,
            disp_min=-1,
            disp_max=1.5,
            group_colors=["red", "blue", "green3"],
            lines_width=30,
            group_bar_height=0.05,
            **heat,
            figsize=(8, 5),
        ),
        "doheatmap_cells_nolegend": lambda: srt.no_legend(
            srt.do_heatmap(a, genes[:6], cells=list(a.obs_names[:500]), **heat, figsize=(6, 4))
        ),
        "vlnplot_multi3": lambda: srt.vln_plot(a, ["MS4A1", "CD3E", "LYZ"], pt_size=0, figsize=(10, 4)),
        "vlnplot_multi4_ncol2": lambda: srt.vln_plot(a, ["MS4A1", "CD3E", "LYZ", "NKG7"], pt_size=0, ncol=2, figsize=(8, 8)),
        "vlnplot_multi_meta": lambda: srt.vln_plot(a, ["nFeature_RNA", "nCount_RNA"], group_by="cell_type", figsize=(9, 5)),
        "ridgeplot_multi2": lambda: srt.ridge_plot(a, ["MS4A1", "LYZ"], ncol=2, figsize=(10, 4)),
        "dimplot_multi_group": lambda: srt.dim_plot(a, group_by=["seurat_clusters", "cell_type"], figsize=(12, 4.5)),
        "dimplot_multi_group_ncol1": lambda: srt.dim_plot(a, group_by=["seurat_clusters", "condition"], ncol=1, figsize=(6, 8)),
        "dimplot_split": lambda: srt.dim_plot(a, split_by="condition", figsize=(9, 4.5)),
        "dimplot_split_label": lambda: srt.no_legend(
            srt.dim_plot(a, group_by="cell_type", split_by="condition", label=True, figsize=(8, 4.5))
        ),
        "dimplot_split_ncol3": lambda: srt.dim_plot(a, split_by="cell_type", ncol=3, figsize=(9, 8)),
        "featureplot_multi2": lambda: srt.feature_plot(a, ["MS4A1", "CD3E"], figsize=(10, 4.5)),
        "featureplot_multi4": lambda: srt.feature_plot(a, ["MS4A1", "CD3E", "LYZ", "NKG7"], figsize=(8, 7)),
        "featureplot_multi3_ncol3": lambda: srt.feature_plot(a, ["MS4A1", "CD3E", "LYZ"], ncol=3, figsize=(12, 4)),
        "featureplot_multi7": lambda: srt.feature_plot(
            a, ["MS4A1", "CD3E", "LYZ", "NKG7", "PPBP", "CD8A", "FCGR3A"], figsize=(10, 9)
        ),
        "featureplot_keepscale_all": lambda: srt.feature_plot(a, ["MS4A1", "LYZ"], keep_scale="all", figsize=(10, 4.5)),
        "featureplot_split": lambda: srt.feature_plot(a, "MS4A1", split_by="condition", figsize=(9, 4.5)),
        "featureplot_split2": lambda: srt.feature_plot(a, ["MS4A1", "LYZ"], split_by="condition", figsize=(9, 8)),
        "featureplot_blend": lambda: srt.feature_plot(a, ["MS4A1", "CD79A"], blend=True, figsize=(14, 4)),
        "featureplot_blend_options": lambda: srt.feature_plot(
            a, ["LYZ", "CD14"], blend=True, blend_threshold=0.3, cols=["lightgrey", "darkgreen", "purple"], figsize=(14, 4)
        ),
        "featurescatter_multi_group": lambda: srt.feature_scatter(
            a, "nCount_RNA", "nFeature_RNA", group_by=["seurat_clusters", "cell_type"], figsize=(12, 4.5)
        ),
        "dimplot_multi_group_split": lambda: srt.dim_plot(
            a, group_by=["seurat_clusters", "cell_type"], split_by="condition", figsize=(9, 8)
        ),
        "featureplot_split_label_cutoff": lambda: srt.feature_plot(
            a, ["MS4A1", "LYZ", "NKG7"], split_by="condition", label=True, max_cutoff="q90", order=True, figsize=(8, 10)
        ),
        "featureplot_multi_cutoffs": lambda: srt.feature_plot(
            a, ["MS4A1", "LYZ"], min_cutoff=["q10", 1], max_cutoff=[3, "q95"], cols=["grey90", "red3"], figsize=(10, 4.5)
        ),
        "featureplot_split_keepscale_null": lambda: srt.feature_plot(
            a, ["MS4A1", "LYZ"], split_by="condition", keep_scale=None, figsize=(9, 8)
        ),
        "featureplot_split_keepscale_all": lambda: srt.feature_plot(
            a, ["MS4A1", "LYZ"], split_by="condition", keep_scale="all", figsize=(9, 8)
        ),
        "featureplot_blend_order_label": lambda: srt.feature_plot(
            a, ["NKG7", "GNLY"], blend=True, order=True, label=True, pt_size=1, figsize=(14, 4)
        ),
        "doheatmap_multi_group": lambda: srt.do_heatmap(
            a, genes[:8], group_by=["seurat_clusters", "condition"], **heat, figsize=(12, 4)
        ),
        "vlnplot_multi_split": lambda: srt.vln_plot(a, ["MS4A1", "LYZ"], split_by="condition", pt_size=0, figsize=(10, 4)),
        "vlnplot_stack": lambda: srt.vln_plot(a, ["IL7R", "LYZ", "MS4A1", "NKG7", "PPBP"], stack=True, figsize=(8, 5)),
        "vlnplot_stack_flip": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ", "MS4A1", "NKG7", "PPBP"], stack=True, flip=True, figsize=(6, 7)
        ),
        "vlnplot_stack_flip_ident": lambda: srt.no_legend(
            srt.vln_plot(
                a, ["IL7R", "LYZ", "MS4A1"], stack=True, flip=True, fill_by="ident", group_by="cell_type", figsize=(6, 6)
            )
        ),
        "vlnplot_stack_samey": lambda: srt.vln_plot(a, ["IL7R", "LYZ", "MS4A1"], stack=True, same_y_lims=True, figsize=(6, 4)),
        "vlnplot_stack_flip_meta": lambda: srt.vln_plot(
            a, ["nFeature_RNA", "nCount_RNA", "LYZ"], stack=True, flip=True, adjust=2, group_by="cell_type", figsize=(6, 6)
        ),
        "vlnplot_stack_idents": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ", "MS4A1", "NKG7"], stack=True, fill_by="ident", idents=["0", "1", "4", "6"], figsize=(6, 4)
        ),
        "vlnplot_stack_flip_cols": lambda: srt.vln_plot(
            a,
            ["IL7R", "LYZ", "MS4A1"],
            stack=True,
            flip=True,
            fill_by="ident",
            cols=["red", "blue", "green3", "orange", "purple", "brown", "pink", "grey40", "cyan3"],
            figsize=(6, 5),
        ),
        "vlnplot_stack_cols_feature": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ", "MS4A1"], stack=True, cols=["red", "blue", "green3"], figsize=(6, 4)
        ),
        "vlnplot_stack_flip_nonoise": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ"], stack=True, flip=True, add_noise=False, figsize=(5, 4)
        ),
        "dimplot_repel": lambda: srt.dim_plot(a, label=True, repel=True, seed=42, figsize=(7, 5)),
        "dimplot_repel_celltype": lambda: srt.no_legend(
            srt.dim_plot(a, group_by="cell_type", label=True, repel=True, seed=42, figsize=(6, 5))
        ),
        "dimplot_repel_size": lambda: srt.dim_plot(
            a, group_by="cell_type", label=True, repel=True, label_size=6, label_color="navy", seed=42, figsize=(8, 5)
        ),
        "dimplot_repel_pca": lambda: srt.no_legend(
            srt.dim_plot(a, reduction="pca", group_by="cell_type", label=True, repel=True, pt_size=0.2, seed=42, figsize=(5, 4))
        ),
        "dimplot_repel_box": lambda: srt.no_legend(
            srt.dim_plot(a, group_by="cell_type", label=True, repel=True, label_box=True, seed=42, figsize=(6, 5))
        ),
        "dimplot_repel_crowded": lambda: srt.no_legend(
            srt.dim_plot(a, reduction="pca", group_by="cell_type", label=True, repel=True, label_size=7, seed=42, figsize=(5, 4))
        ),
        "dimplot_repel_box_crowded": lambda: srt.no_legend(
            srt.dim_plot(
                a,
                reduction="pca",
                group_by="cell_type",
                label=True,
                repel=True,
                label_box=True,
                label_size=5,
                seed=42,
                figsize=(5, 4),
            )
        ),
        "dimplot_repel_split": lambda: srt.dim_plot(a, split_by="condition", label=True, repel=True, seed=42, figsize=(9, 4)),
        "dimplot_repel_multi": lambda: srt.dim_plot(
            a, group_by=["seurat_clusters", "cell_type"], label=True, repel=True, seed=42, figsize=(11, 4.5)
        ),
        "dimplot_repel_shuffle": lambda: srt.dim_plot(a, label=True, repel=True, shuffle=True, seed=7, figsize=(7, 5)),
        "featureplot_repel": lambda: srt.feature_plot(a, "LYZ", label=True, repel=True, seed=42, figsize=(7, 5)),
        "featureplot_repel_multi": lambda: srt.feature_plot(a, ["LYZ", "MS4A1"], label=True, repel=True, seed=42, figsize=(9, 4)),
        "vlnplot_raster": lambda: srt.vln_plot(a, "LYZ", raster=True, figsize=(7, 5)),
        "vlnplot_raster_split": lambda: srt.vln_plot(
            a, "LYZ", group_by="cell_type", split_by="condition", raster=True, figsize=(7, 5)
        ),
        "vlnplot_raster_dpi": lambda: srt.vln_plot(a, "MS4A1", pt_size=2, raster=True, raster_dpi=300, figsize=(6, 4)),
        "vlnplot_raster_multi": lambda: srt.vln_plot(a, ["LYZ", "MS4A1"], raster=True, figsize=(9, 4)),
        "vlnplot_stacksplit": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ", "MS4A1"], stack=True, group_by="cell_type", split_by="condition", figsize=(8, 5)
        ),
        "vlnplot_stacksplit_flip": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ", "MS4A1"], stack=True, flip=True, group_by="cell_type", split_by="condition", figsize=(7, 6)
        ),
        "vlnplot_stacksplit_half_flip": lambda: srt.vln_plot(
            a,
            ["IL7R", "LYZ", "MS4A1"],
            stack=True,
            flip=True,
            group_by="cell_type",
            split_by="condition",
            split_plot=True,
            figsize=(7, 6),
        ),
        "vlnplot_stacksplit_cols": lambda: srt.vln_plot(
            a, ["IL7R", "LYZ", "MS4A1"], stack=True, flip=True, split_by="condition", cols=["orange", "steelblue"], figsize=(7, 6)
        ),
        "vlnplot_stacksplit_interaction": lambda: srt.vln_plot(
            a, ["LYZ", "NKG7"], stack=True, split_by="condition", idents=["0", "1", "4"], cols="interaction", figsize=(7, 4)
        ),
        "vlnplot_stacksplit_samey": lambda: srt.no_legend(
            srt.vln_plot(
                a, ["IL7R", "LYZ", "MS4A1"], stack=True, flip=True, split_by="condition", same_y_lims=True, figsize=(6, 5)
            )
        ),
        "featurescatter_split": lambda: srt.feature_scatter(
            a, "nCount_RNA", "nFeature_RNA", split_by="condition", figsize=(9, 4.5)
        ),
    }


SUITES = {"easy": cases_easy, "easy_extra": cases_easy_extra, "medium": cases_medium, "hard": cases_hard}


def main():
    suite, h5ad, ref_dir, out_dir = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
    only = set(sys.argv[5:])
    out_dir.mkdir(parents=True, exist_ok=True)
    srt.set_font("Liberation Sans")
    srt.set_profile(
        seurat=os.environ.get("SEURATPLOT_SEURAT"),
        ggplot2=os.environ.get("SEURATPLOT_GGPLOT2"),
        r=os.environ.get("SEURATPLOT_R"),
        rlang=os.environ.get("SEURATPLOT_RLANG"),
        arch=os.environ.get("SEURATPLOT_ARCH", "x86_64"),
        ggrepel=os.environ.get("SEURATPLOT_GGREPEL"),
    )
    print("profile:", srt.get_profile().label)
    a = ad.read_h5ad(h5ad)
    reports = []
    for name, make in SUITES[suite](a, ref_dir).items():
        if only and name not in only:
            continue
        if not (ref_dir / f"{name}.svg").exists():
            print(f"{name:34s} no reference")
            continue
        try:
            fig = make()
        except (AttributeError, NotImplementedError) as err:
            print(f"{name:34s} not available: {err}")
            continue
        except Exception as err:  # keep going so one failure does not hide the rest
            print(f"{name:34s} FAILED: {type(err).__name__}: {err}")
            continue
        ref = parse_svg(ref_dir / f"{name}.svg")
        rep = compare_geometry(name, ref, figure_elements(fig))
        info = json.load(open(ref_dir / f"{name}.json"))
        if (ref_dir / f"{name}.pdf").exists() and info.get("gtable_pdf"):
            mine_pdf = figure_elements(fig, metrics="afm")
            pdf_rep = compare_geometry(name, parse_pdf(ref_dir / f"{name}.pdf"), mine_pdf)
            rep.pdf_text_err = pdf_rep.text_pos_err if not pdf_rep.text_mismatch else float("inf")
            want_pdf = raster_panel(info, "gtable_pdf")
            edges = lambda r: np.array([r[0], r[1], r[0] + r[2], r[1] + r[3]])  # noqa: E731
            rep.pdf_panel_err = float(np.abs(edges(want_pdf) - edges(mine_pdf["panel"])).max())
            fig.savefig(out_dir / f"{name}.pdf")
        png = out_dir / f"{name}.png"
        fig.savefig(png, dpi=100)
        want = raster_panel(info)
        if want is not None:
            got = figure_panel(fig)
            edges = lambda r: np.array([r[0], r[1], r[0] + r[2], r[1] + r[3]])  # noqa: E731
            rep.raster_panel_err = float(np.abs(edges(want) - edges(got)).max())
        plt.close(fig)
        compare_images(ref_dir / f"{name}.png", png, out_dir / f"{name}_compare.png", rep)
        reports.append(rep)
        print(rep.row())
        if rep.text_mismatch:
            print("    unmatched text:", rep.text_mismatch[:8])
    worst = max((r.text_pos_err for r in reports if np.isfinite(r.text_pos_err)), default=float("nan"))
    print(f"cases: {len(reports)}  worst text position error: {worst:.2f} pt")


if __name__ == "__main__":
    main()
