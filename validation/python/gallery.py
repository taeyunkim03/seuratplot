"""Build a three way gallery: Seurat in R, SeuratPlot, and scanpy's defaults.

Usage: python gallery.py <reference.h5ad> <r_reference_dir> <seuratplot_png_dir> <output.png> [easy|medium|hard]
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import anndata as ad  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import scanpy as sc  # noqa: E402
from PIL import Image, ImageDraw, ImageFont  # noqa: E402

ROWS = [
    ("DimPlot", "dimplot_celltype", lambda a: sc.pl.umap(a, color="cell_type", show=False, return_fig=True)),
    (
        "DimPlot, label = TRUE",
        "dimplot_label",
        lambda a: sc.pl.umap(a, color="seurat_clusters", legend_loc="on data", show=False, return_fig=True),
    ),
    ("FeaturePlot", "featureplot_ms4a1", lambda a: sc.pl.umap(a, color="MS4A1", show=False, return_fig=True)),
    (
        "FeatureScatter",
        "featurescatter_genes",
        lambda a: sc.pl.scatter(a, x="MS4A1", y="CD79A", color="seurat_clusters", show=False).figure,
    ),
    ("ElbowPlot", "elbowplot_default", lambda a: _variance(a)),
]


MARKERS = ["IL7R", "CCR7", "CD14", "LYZ", "MS4A1", "CD8A", "FCGR3A", "NKG7", "PPBP"]
GROUPED = {"T": ["IL7R", "CCR7", "CD8A"], "Myeloid": ["CD14", "LYZ", "FCGR3A"], "B": ["MS4A1", "CD79A"]}


def _figure(result):
    return plt.gcf()


ROWS_MEDIUM = [
    ("DotPlot", "dotplot_default", lambda a: _figure(sc.pl.dotplot(a, MARKERS, groupby="seurat_clusters", show=False))),
    (
        "DotPlot, group.by and RotatedAxis()",
        "dotplot_celltype_rotated",
        lambda a: _figure(sc.pl.dotplot(a, MARKERS, groupby="cell_type", show=False)),
    ),
    (
        "DotPlot, features as a named list",
        "dotplot_grouped",
        lambda a: _figure(sc.pl.dotplot(a, GROUPED, groupby="cell_type", show=False)),
    ),
    ("VlnPlot", "vlnplot_default", lambda a: _figure(sc.pl.violin(a, "MS4A1", groupby="seurat_clusters", show=False))),
    (
        "VlnPlot, group.by",
        "vlnplot_celltype",
        lambda a: _figure(sc.pl.violin(a, "LYZ", groupby="cell_type", rotation=45, show=False)),
    ),
    ("VlnPlot, split.by", "vlnplot_split", None),
    ("RidgePlot", "ridgeplot_default", None),
]


HEAT = [
    "IL7R",
    "CCR7",
    "CD14",
    "LYZ",
    "S100A4",
    "MS4A1",
    "CD79A",
    "CD8A",
    "FCGR3A",
    "MS4A7",
    "GNLY",
    "NKG7",
    "FCER1A",
    "CST3",
    "PPBP",
]

ROWS_HARD = [
    ("DoHeatmap", "doheatmap_default", lambda a: _figure(sc.pl.heatmap(a, HEAT, groupby="seurat_clusters", show=False))),
    ("DoHeatmap, group.by", "doheatmap_celltype", lambda a: _figure(sc.pl.heatmap(a, HEAT, groupby="cell_type", show=False))),
    (
        "FeaturePlot, four features",
        "featureplot_multi4",
        lambda a: sc.pl.umap(a, color=["MS4A1", "CD3E", "LYZ", "NKG7"], ncols=2, show=False, return_fig=True),
    ),
    ("FeaturePlot, split.by", "featureplot_split2", None),
    ("FeaturePlot, blend = TRUE", "featureplot_blend", None),
    ("DimPlot, split.by", "dimplot_split", None),
    (
        "DimPlot, two group.by",
        "dimplot_multi_group",
        lambda a: sc.pl.umap(a, color=["seurat_clusters", "cell_type"], show=False, return_fig=True),
    ),
    (
        "VlnPlot, three features",
        "vlnplot_multi3",
        lambda a: _figure(sc.pl.violin(a, ["MS4A1", "CD3E", "LYZ"], groupby="seurat_clusters", show=False)),
    ),
]

SUITES = {"easy": None, "medium": ROWS_MEDIUM, "hard": ROWS_HARD}
# Wide figures are shown smaller on the sheet so three of them fit side by side.
MAX_WIDTH = {"hard": 760}


def _fit(img, limit):
    if limit is None or img.width <= limit:
        return img
    return img.resize((limit, round(img.height * limit / img.width)), Image.LANCZOS)


def _variance(a):
    a = a.copy()
    var = a.uns["pca"]["variance"]
    a.uns["pca"]["variance_ratio"] = var / var.sum()
    sc.pl.pca_variance_ratio(a, n_pcs=20, show=False)
    return plt.gcf()


def _placeholder(size, font):
    img = Image.new("RGB", size, "white")
    draw = ImageDraw.Draw(img)
    text = "no equivalent call in scanpy"
    box = draw.textbbox((0, 0), text, font=font)
    draw.text(((size[0] - box[2]) / 2, (size[1] - box[3]) / 2), text, fill=(130, 130, 130), font=font)
    return img


def sheet(rows, a, out: str, limit: int | None = None) -> None:
    """Compose rows of ``(title, r_png, seuratplot_png, scanpy_call)`` into one picture."""
    font = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", 22)
    small = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf", 18)
    tmp = Path(tempfile.mkdtemp(prefix="scanpy_defaults_"))
    built = []
    for title, r_png, p_png, make in rows:
        r_img = _fit(Image.open(r_png).convert("RGB"), limit)
        p_img = _fit(Image.open(p_png).convert("RGB"), limit)
        if make is None:
            s_img = _placeholder((r_img.width * 2 // 3, r_img.height), small)
        else:
            fig = make(a)
            fig.savefig(tmp / Path(r_png).name, dpi=100, bbox_inches="tight")
            plt.close("all")
            s_img = Image.open(tmp / Path(r_png).name).convert("RGB")
            scale = min(r_img.height / s_img.height, r_img.width / s_img.width)
            s_img = s_img.resize((int(s_img.width * scale), int(s_img.height * scale)), Image.LANCZOS)
        built.append((title, [r_img, p_img, s_img]))
    pad, head = 16, 34
    col_w = [max(r[1][i].width for r in built) for i in range(3)]
    width = sum(col_w) + pad * 4
    height = head + sum(r[1][0].height + head + pad for r in built)
    page = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(page)
    x = pad
    for label, w in zip(["Seurat in R", "SeuratPlot", "scanpy default"], col_w, strict=False):
        draw.text((x + 6, 6), label, fill=(0, 0, 0), font=font)
        x += w + pad
    y = head
    for title, imgs in built:
        draw.text((pad + 6, y + 6), title, fill=(90, 90, 90), font=small)
        y += head
        x = pad
        for img, w in zip(imgs, col_w, strict=False):
            page.paste(img, (x, y))
            draw.rectangle([x - 1, y - 1, x + img.width, y + img.height], outline=(210, 210, 210))
            x += w + pad
        y += imgs[0].height + pad
    page.save(out)
    print(out, page.size)


def main(h5ad: str, r_dir: str, pt_dir: str, out: str, suite: str = "easy") -> None:
    a = ad.read_h5ad(h5ad)
    rows = [
        (title, Path(r_dir) / f"{name}.png", Path(pt_dir) / f"{name}.png", make)
        for title, name, make in SUITES.get(suite) or ROWS
    ]
    sheet(rows, a, out, MAX_WIDTH.get(suite))


if __name__ == "__main__":
    main(*sys.argv[1:6])
