# User guide

The details behind the short [README](../README.md).

## Arguments

Arguments keep Seurat's names with dots turned into underscores, and the defaults are Seurat's.

| Seurat | SeuratPlot | Note |
| --- | --- | --- |
| `object` | `adata` | The AnnData object |
| `group.by`, `split.by`, `pt.size`, `label.size` and so on | `group_by`, `split_by`, `pt_size`, `label_size` | Dots become underscores |
| `TRUE`, `FALSE`, `NULL` | `True`, `False`, `None` | |
| `c("a", "b")` | `["a", "b"]` | |
| `assay` | | Not needed. An AnnData object holds one assay |
| `slot`, `layer` | `layer`, `use_raw` | See the next section. `do_heatmap` keeps `slot` |
| `raster.dpi = c(512, 512)` | `raster_dpi=(512, 512)` | |
| `width` and `height` of `ggsave` | `figsize=(width, height)` | Inches |
| | `ax` | Draw into an existing matplotlib Axes |

The full list, with every argument of every function, is in [arguments.md](arguments.md).

## How AnnData maps to Seurat

| Seurat | AnnData |
| --- | --- |
| Active identity | `group_by`, or the first of `seurat_clusters`, `leiden`, `louvain` |
| `data` layer | `adata.raw` if present, else `adata.X`, or the `layer` you pass |
| `scale.data` layer | Computed from the `data` layer the way `ScaleData` does it, or the `layer` you pass |
| Reductions | `adata.obsm["X_umap"]` and so on, searched as umap, tsne, pca |
| PCA standard deviations | `adata.uns["pca"]["variance"]` |
| Metadata columns | `adata.obs` |

Colours come from ggplot2's hue palette. Colours stored by scanpy in `adata.uns` are not used.

Seurat plots log-normalised expression. If your `adata.X` holds scaled values, keep the log-normalised ones in `adata.raw` or in a layer and SeuratPlot will use them.

## Matching your R setup

Seurat and ggplot2 changed a few details over time. Tell SeuratPlot which versions you want to match. The default is the newest tested pair.

```python
srt.set_profile(seurat="5.5.1", ggplot2="4.0.5", r="4.5.3", rlang="1.3.0")
```

Run `packageVersion("Seurat")`, `packageVersion("ggplot2")`, `packageVersion("rlang")` and `R.version.string` in R to find yours. The R version only matters for the density curves of violin and ridge plots, which changed by about a tenth of a percent in R 4.4.0. The rlang version decides which of two legends comes first, because ggplot2 orders legends by a hash that rlang changed in 1.3.0.

One more setting is the processor R ran on. R adds numbers with more digits on Intel and AMD than on Apple Silicon, and the last bit can decide the order of two legends. SeuratPlot assumes the processor of the machine it runs on. If your R figures come from another kind of machine, for example a Linux server while you plot on an M-series Mac, add `arch="x86_64"`. The other value is `"arm64"`.

Labels placed with `repel=True` follow ggrepel 0.9.7 and later. Add `ggrepel="0.9.6"` if yours is older.

R uses Helvetica on macOS and Arial on Windows. SeuratPlot looks for the same fonts, then for open fonts with the same metrics. Use `srt.set_font("Arial")` to pick one.

## Saving figures

| You save | It matches |
| --- | --- |
| `fig.savefig("plot.png", dpi=300)` | `ggsave("plot.png")`, which uses the ragg device |
| `fig.savefig("plot.pdf")` | R's `pdf()` device |
| `fig.savefig("plot.svg")` | svglite |

Text in a PDF is stored as Helvetica text, the way R writes it, so it stays editable in Illustrator or Inkscape. Scatter plots with more than 100,000 cells are drawn as an image inside the figure, as Seurat does, while axes and text stay vector. The points of a violin plot become an image above the same number of cells.

In Jupyter, the inline backend crops the white margin of every figure, which shifts the layout. Turn that off to see figures as they will be saved.

```python
%config InlineBackend.print_figure_kwargs = {"bbox_inches": None}
```

## How it is checked

Every plot is drawn in R with real Seurat and compared with SeuratPlot at four levels.

1. The numbers behind the plot. Dot plot values, legend hashes and heatmap scaling match bit for bit. Density curves match to about 1e-14.
2. Text, points and outlines against R's vector output.
3. The position of the plotting area against R's layout on the PNG and the PDF device.
4. The rendered PNG against R's PNG, pixel by pixel.

Tested against real installs of Seurat 4.4.0, 5.1.0 and 5.5.1 with ggplot2 3.5.2, and Seurat 5.5.1 and 6.0.1 with ggplot2 4.0.5. The latest results are in [parity_report.md](parity_report.md). The scripts are in `validation/` and the stored references used by the tests are in `tests/data/`.

How the library is built is described in [design.md](design.md).
