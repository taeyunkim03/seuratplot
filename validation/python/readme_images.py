"""Build the pictures shown in the README.

Usage: python readme_images.py <reference.h5ad> <r_reference_root> <seuratplot_output_root> <docs/images>

The two roots hold one folder per suite, ``easy``, ``medium`` and ``hard``, as
written by ``reference_*.R`` and ``run_parity.py``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import gallery
from PIL import Image, ImageDraw, ImageFont

COMPARE = [
    ("DimPlot", "easy", "dimplot_label"),
    ("DotPlot", "medium", "dotplot_default"),
    ("VlnPlot", "medium", "vlnplot_default"),
    ("DoHeatmap", "hard", "doheatmap_default"),
]

TILES = [
    ("dim_plot", "easy", "dimplot_label"),
    ("dim_plot, split_by", "hard", "dimplot_split"),
    ("dim_plot, repel", "hard", "dimplot_repel_celltype"),
    ("feature_plot", "easy", "featureplot_ms4a1"),
    ("feature_plot, several features", "hard", "featureplot_multi4"),
    ("feature_plot, split_by", "hard", "featureplot_split2"),
    ("feature_plot, blend", "hard", "featureplot_blend"),
    ("feature_scatter", "easy", "featurescatter_genes"),
    ("elbow_plot", "easy", "elbowplot_default"),
    ("dot_plot", "medium", "dotplot_default"),
    ("vln_plot", "medium", "vlnplot_default"),
    ("vln_plot, split_by", "medium", "vlnplot_split"),
    ("vln_plot, stack and split_by", "hard", "vlnplot_stacksplit_flip"),
    ("vln_plot, stack and flip", "hard", "vlnplot_stack_flip"),
    ("ridge_plot", "medium", "ridgeplot_default"),
    ("do_heatmap", "hard", "doheatmap_default"),
    ("several features", "hard", "vlnplot_multi3"),
]


def scanpy_call(suite: str, name: str):
    rows = {"easy": gallery.ROWS, "medium": gallery.ROWS_MEDIUM, "hard": gallery.ROWS_HARD}[suite]
    return next(make for _, key, make in rows if key == name)


def tiles(pt_root: Path, out: Path, columns: int = 3, cell: int = 620, max_height: int = 470) -> None:
    font = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", 20)
    pad, head = 18, 32
    images = []
    for title, suite, name in TILES:
        img = Image.open(pt_root / suite / f"{name}.png").convert("RGB")
        scale = min(cell / img.width, max_height / img.height)
        images.append((title, img.resize((int(img.width * scale), int(img.height * scale)), Image.LANCZOS)))
    rows = [images[i : i + columns] for i in range(0, len(images), columns)]
    height = pad + sum(head + max(img.height for _, img in row) + pad for row in rows)
    page = Image.new("RGB", (pad + columns * (cell + pad), height), "white")
    draw = ImageDraw.Draw(page)
    y = pad
    for row in rows:
        tall = max(img.height for _, img in row)
        for j, (title, img) in enumerate(row):
            x = pad + j * (cell + pad)
            draw.text((x + 4, y + 4), title, fill=(60, 60, 60), font=font)
            page.paste(img, (x + (cell - img.width) // 2, y + head + (tall - img.height) // 2))
        y += head + tall + pad
    page.save(out)
    print(out, page.size)


def main(h5ad: str, r_root: str, pt_root: str, out_dir: str) -> None:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(h5ad)
    rows = [
        (title, Path(r_root) / suite / f"{name}.png", Path(pt_root) / suite / f"{name}.png", scanpy_call(suite, name))
        for title, suite, name in COMPARE
    ]
    gallery.sheet(rows, a, str(out / "comparison.png"), limit=640)
    tiles(Path(pt_root), out / "gallery.png")


if __name__ == "__main__":
    main(*sys.argv[1:5])
