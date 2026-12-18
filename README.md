# SeuratPlot

SeuratPlot draws Seurat's plots from an AnnData object in Python. The goal is a figure you cannot tell apart from R's output when the two sit side by side.

![Seurat in R, SeuratPlot and scanpy side by side](docs/images/comparison.png)

The same data drawn three ways. Left is Seurat in R, the middle is SeuratPlot and the right is scanpy's default.

SeuratPlot is an independent project. It is not affiliated with the Seurat developers or the Satija Lab.

## Install

```bash
pip install seuratplot
```

Python 3.10 or newer. The only dependencies are numpy, pandas, scipy, matplotlib and anndata. Developed and tested on Linux. It also runs on macOS. Windows is untested.

## Quick start

```python
import scanpy as sc
import seuratplot as srt

adata = sc.read_h5ad("my_data.h5ad")

fig = srt.dim_plot(adata, group_by="cell_type", label=True)
fig.savefig("dimplot.png", dpi=300)
fig.savefig("dimplot.pdf")

srt.feature_plot(adata, ["MS4A1", "LYZ", "NKG7", "PPBP"])
srt.rotated_axis(srt.dot_plot(adata, ["MS4A1", "CD79A", "LYZ"], group_by="cell_type"))
srt.vln_plot(adata, "MS4A1", group_by="cell_type")
srt.do_heatmap(adata, ["MS4A1", "CD79A", "LYZ", "NKG7"], group_by="cell_type")
```

Every function returns a matplotlib `Figure`. Arguments keep Seurat's names with dots turned into underscores, and the defaults are Seurat's. The notebook in `examples/seuratplot_tour.ipynb` goes through every plot.

## Plots

![Every plot type](docs/images/gallery.png)

| Seurat | SeuratPlot |
| --- | --- |
| `DimPlot` | `srt.dim_plot` |
| `FeaturePlot` | `srt.feature_plot` |
| `FeatureScatter` | `srt.feature_scatter` |
| `ElbowPlot` | `srt.elbow_plot` |
| `DotPlot` | `srt.dot_plot` |
| `VlnPlot` | `srt.vln_plot` |
| `RidgePlot` | `srt.ridge_plot` |
| `DoHeatmap` | `srt.do_heatmap` |

Seurat's own names work too, for example `srt.DimPlot`. `srt.no_legend(fig)`, `srt.rotated_axis(fig)` and `srt.plot_data(fig)` stand in for `+ NoLegend()`, `+ RotatedAxis()` and `p$data`.

## Matching your R setup

Seurat and ggplot2 changed a few details over time. Tell SeuratPlot which versions you want to match. The default is the newest tested pair.

```python
srt.set_profile(seurat="5.5.1", ggplot2="4.0.5")
```

Tested against Seurat 4.4.0, 5.1.0, 5.5.1 and 6.0.1 with ggplot2 3.5.2 and 4.0.5. If your R figures come from another kind of machine than the one you plot on, for example a Linux server and an M-series Mac, see the [user guide](docs/guide.md) for the `arch` setting.

## Learn more

- [User guide](docs/guide.md) covers arguments, how AnnData maps to Seurat, R versions, fonts and saving.
- [Every argument of every function](docs/arguments.md)
- [Known differences from Seurat](docs/known_differences.md)
- [Parity report](docs/parity_report.md) and [how the library is built](docs/design.md)

## Credits and license

The plots come from [Seurat](https://satijalab.org/seurat/), drawn with [ggplot2](https://ggplot2.tidyverse.org/), [cowplot](https://wilkelab.org/cowplot/), [patchwork](https://patchwork.data-imaginist.com/) and [ggridges](https://wilkelab.org/ggridges/). If you use these plots in a paper, please cite Seurat.

GPL-3.0-or-later. See [LICENSE](LICENSE) and [NOTICE.md](NOTICE.md). The license covers the library. Figures you make with it are yours.
