# Changelog

## 0.1.0 (2026-12-22)

First release. Licensed under GPL-3.0-or-later.

### Plots

- `dim_plot`, `feature_plot`, `feature_scatter` and `elbow_plot`.
- `dot_plot`, `vln_plot` and `ridge_plot`, with the same numbers as Seurat.
- `do_heatmap`, with Seurat's scaling, group bar, labels and legends.
- Several features or groupings in one call, laid out with patchwork's spacing. `ncol` and `combine=False` are supported.
- `split_by` for `dim_plot`, `feature_plot`, `feature_scatter`, `dot_plot` and `vln_plot`.
- `feature_plot(blend=True)`.
- `vln_plot(stack=True)` with `flip`, `fill_by` and `split_by`.
- `repel=True` for the labels of `dim_plot` and `feature_plot`, a port of ggrepel's label placement.
- Violin points drawn as one image above 100,000 cells, as Seurat does with ggrastr.
- Raster mode for scatter plots with more than 100,000 cells.

### Matching R

- Themes, units, fonts, colours, legends and colour bars follow ggplot2 and cowplot.
- PNG output follows R's ragg device, PDF output follows `pdf()` and SVG output follows svglite.
- `set_profile` selects the Seurat, ggplot2, R, rlang and ggrepel versions to match, and the kind of processor R ran on. Tested with Seurat 4.4.0, 5.1.0, 5.5.1 and 6.0.1 and with ggplot2 3.5.2 and 4.0.5.

### Helpers

- `no_legend`, `rotated_axis`, `plot_data`, `hue_pal`, `set_font` and `set_text_rendering`.
