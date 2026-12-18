# Seurat arguments in SeuratPlot

Every Seurat argument keeps its name with dots turned into underscores. `TRUE`, `FALSE` and `NULL` become `True`, `False` and `None`, and a vector `c(...)` becomes a list.

The tables list every argument of each Seurat function, taken from Seurat 5.5.1, and what SeuratPlot does with it.

## DimPlot

`srt.dim_plot`, also available as `srt.DimPlot`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `dims` | `dims` | `(1, 2)` |  |
| `cells` | `cells` | `None` |  |
| `cols` | `cols` | `None` |  |
| `pt.size` | `pt_size` | `None` |  |
| `reduction` | `reduction` | `None` |  |
| `group.by` | `group_by` | `None` |  |
| `split.by` | `split_by` | `None` |  |
| `shape.by` |  | | Not built. |
| `order` | `order` | `None` |  |
| `shuffle` | `shuffle` | `False` |  |
| `seed` | `seed` | `1` | Also the seed for `repel`. |
| `label` | `label` | `False` |  |
| `label.size` | `label_size` | `4` |  |
| `label.color` | `label_color` | `"black"` |  |
| `label.box` | `label_box` | `False` |  |
| `repel` | `repel` | `False` | Labels are placed as ggrepel places them. With `shuffle` the result matches R as it is, otherwise after `set.seed(seed)`. |
| `alpha` | `alpha` | `1` |  |
| `stroke.size` | `stroke_size` | `None` |  |
| `cells.highlight` | `cells_highlight` | `None` |  |
| `cols.highlight` | `cols_highlight` | `"#DE2D26"` |  |
| `sizes.highlight` | `sizes_highlight` | `1` |  |
| `na.value` | `na_value` | `"grey50"` |  |
| `ncol` | `ncol` | `None` |  |
| `combine` | `combine` | `True` |  |
| `raster` | `raster` | `None` |  |
| `raster.dpi` | `raster_dpi` | `(512, 512)` |  |
| `label.size.cutoff` |  | | Not built. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## FeaturePlot

`srt.feature_plot`, also available as `srt.FeaturePlot`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `features` | `features` | required |  |
| `dims` | `dims` | `(1, 2)` |  |
| `cells` | `cells` | `None` |  |
| `cols` | `cols` | `None` | Two or more colours. A single palette name is not built. |
| `pt.size` | `pt_size` | `None` |  |
| `alpha` | `alpha` | `1` |  |
| `stroke.size` | `stroke_size` | `None` |  |
| `order` | `order` | `False` |  |
| `min.cutoff` | `min_cutoff` | `None` |  |
| `max.cutoff` | `max_cutoff` | `None` |  |
| `reduction` | `reduction` | `None` |  |
| `split.by` | `split_by` | `None` |  |
| `keep.scale` | `keep_scale` | `"feature"` |  |
| `shape.by` |  | | Not built. |
| `slot` |  | | Use `layer` and `use_raw`. |
| `assay` |  | | Not needed. An AnnData object holds one assay. |
| `blend` | `blend` | `False` | Not together with `split_by`. |
| `blend.threshold` | `blend_threshold` | `0.5` |  |
| `label` | `label` | `False` |  |
| `label.size` | `label_size` | `4` |  |
| `label.color` | `label_color` | `"black"` |  |
| `repel` | `repel` | `False` | Labels are placed as ggrepel places them, matching R after `set.seed(seed)`. |
| `ncol` | `ncol` | `None` |  |
| `coord.fixed` |  | | Not built. |
| `by.col` |  | | Not built. Panels are arranged as with `by.col = TRUE`. |
| `sort.cell` | `order` | | Seurat's old name for `order`. |
| `interactive` |  | | Not built. |
| `combine` | `combine` | `True` |  |
| `raster` | `raster` | `None` |  |
| `raster.dpi` | `raster_dpi` | `(512, 512)` |  |
| | `layer` | `None` | Layer of the AnnData object to read expression from. |
| | `use_raw` | `None` | Read expression from `adata.raw`. Default is to use it when it exists. |
| | `group_by` | `None` | Grouping used for the labels. |
| | `seed` | `1` | Seed of R's random numbers for `repel`. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## FeatureScatter

`srt.feature_scatter`, also available as `srt.FeatureScatter`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `feature1` | `feature1` | required |  |
| `feature2` | `feature2` | required |  |
| `cells` | `cells` | `None` |  |
| `shuffle` | `shuffle` | `False` |  |
| `seed` | `seed` | `1` |  |
| `group.by` | `group_by` | `None` |  |
| `split.by` | `split_by` | `None` |  |
| `cols` | `cols` | `None` |  |
| `pt.size` | `pt_size` | `1` |  |
| `shape.by` |  | | Not built. |
| `span` |  | | Not built. |
| `smooth` |  | | Not built. |
| `combine` | `combine` | `True` |  |
| `slot` |  | | Use `layer` and `use_raw`. |
| `plot.cor` | `plot_cor` | `True` |  |
| `ncol` | `ncol` | `None` |  |
| `raster` | `raster` | `None` |  |
| `raster.dpi` | `raster_dpi` | `(512, 512)` |  |
| `jitter` |  | | Not built. |
| `log` |  | | Not built. |
| | `layer` | `None` | Layer of the AnnData object to read expression from. |
| | `use_raw` | `None` | Read expression from `adata.raw`. Default is to use it when it exists. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## ElbowPlot

`srt.elbow_plot`, also available as `srt.ElbowPlot`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `ndims` | `ndims` | `20` |  |
| `reduction` | `reduction` | `"pca"` |  |
| `plot_type` | `plot_type` | `"stdev"` |  |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## DotPlot

`srt.dot_plot`, also available as `srt.DotPlot`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `features` | `features` | required | A list, or a dictionary for labelled blocks of features. |
| `assay` |  | | Not needed. An AnnData object holds one assay. |
| `cols` | `cols` | `("lightgrey", "blue")` |  |
| `col.min` | `col_min` | `-2.5` |  |
| `col.max` | `col_max` | `2.5` |  |
| `dot.min` | `dot_min` | `0` |  |
| `dot.scale` | `dot_scale` | `6` |  |
| `idents` | `idents` | `None` |  |
| `group.by` | `group_by` | `None` |  |
| `split.by` | `split_by` | `None` |  |
| `cluster.idents` | `cluster_idents` | `False` |  |
| `scale` | `scale` | `True` |  |
| `scale.by` | `scale_by` | `"radius"` |  |
| `scale.min` | `scale_min` | `None` |  |
| `scale.max` | `scale_max` | `None` |  |
| | `layer` | `None` | Layer of the AnnData object to read expression from. |
| | `use_raw` | `None` | Read expression from `adata.raw`. Default is to use it when it exists. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## VlnPlot

`srt.vln_plot`, also available as `srt.VlnPlot`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `features` | `features` | required |  |
| `cols` | `cols` | `None` |  |
| `pt.size` | `pt_size` | `None` |  |
| `alpha` | `alpha` | `1` |  |
| `idents` | `idents` | `None` |  |
| `sort` | `sort` | `False` |  |
| `assay` |  | | Not needed. An AnnData object holds one assay. |
| `group.by` | `group_by` | `None` |  |
| `split.by` | `split_by` | `None` |  |
| `adjust` | `adjust` | `1` |  |
| `y.max` | `y_max` | `None` |  |
| `same.y.lims` | `same_y_lims` | `False` |  |
| `log` | `log` | `False` |  |
| `ncol` | `ncol` | `None` |  |
| `slot` |  | | Use `layer` and `use_raw`. |
| `layer` | `layer` | `None` | With `use_raw`, picks where expression is read from. |
| `split.plot` | `split_plot` | `False` | With `stack` only together with `flip`, as in Seurat. |
| `stack` | `stack` | `False` | Not together with `sort` or `log`. |
| `combine` | `combine` | `True` |  |
| `fill.by` | `fill_by` | `None` | Used with `stack`. Default is `"feature"`. |
| `flip` | `flip` | `False` |  |
| `add.noise` | `add_noise` | `True` |  |
| `raster` | `raster` | `None` | Default draws the points as an image above 100,000 cells, as Seurat does when ggrastr is installed. |
| `raster.dpi` | `raster_dpi` | `None` | Default is 300 from Seurat 5.3.0 on and 72.27 before. |
| | `use_raw` | `None` | Read expression from `adata.raw`. Default is to use it when it exists. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## RidgePlot

`srt.ridge_plot`, also available as `srt.RidgePlot`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `features` | `features` | required |  |
| `cols` | `cols` | `None` |  |
| `idents` | `idents` | `None` |  |
| `sort` | `sort` | `False` |  |
| `assay` |  | | Not needed. An AnnData object holds one assay. |
| `group.by` | `group_by` | `None` |  |
| `y.max` | `y_max` | `None` |  |
| `same.y.lims` | `same_y_lims` | `False` |  |
| `log` | `log` | `False` |  |
| `ncol` | `ncol` | `None` |  |
| `slot` |  | | Use `layer` and `use_raw`. |
| `layer` | `layer` | `None` | With `use_raw`, picks where expression is read from. |
| `stack` |  | | Not built for this plot. |
| `combine` | `combine` | `True` |  |
| `fill.by` |  | | Not built for this plot. |
| | `use_raw` | `None` | Read expression from `adata.raw`. Default is to use it when it exists. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## DoHeatmap

`srt.do_heatmap`, also available as `srt.DoHeatmap`.

| Seurat | SeuratPlot | Default | Note |
| --- | --- | --- | --- |
| `object` | `adata` | | The AnnData object. |
| `features` | `features` | `None` |  |
| `cells` | `cells` | `None` |  |
| `group.by` | `group_by` | `None` | Default is the active identity. |
| `group.bar` | `group_bar` | `True` |  |
| `group.colors` | `group_colors` | `None` |  |
| `disp.min` | `disp_min` | `-2.5` |  |
| `disp.max` | `disp_max` | `None` |  |
| `slot` | `slot` | `"scale.data"` | `"scale.data"` or `"data"`. |
| `assay` |  | | Not needed. An AnnData object holds one assay. |
| `label` | `label` | `True` |  |
| `size` | `size` | `5.5` |  |
| `hjust` | `hjust` | `0` |  |
| `vjust` | `vjust` | `0` |  |
| `angle` | `angle` | `45` |  |
| `raster` | `raster` | `True` | Accepted. The heatmap is always drawn as an image. |
| `draw.lines` | `draw_lines` | `True` |  |
| `lines.width` | `lines_width` | `None` |  |
| `group.bar.height` | `group_bar_height` | `0.02` |  |
| `combine` | `combine` | `True` |  |
| | `layer` | `None` | Layer of the AnnData object to read expression from. |
| | `use_raw` | `None` | Read expression from `adata.raw`. Default is to use it when it exists. |
| | `figsize` | `None` | Figure size in inches, like `width` and `height` in `ggsave`. |
| | `ax` | `None` | Draw into an existing matplotlib Axes. |

## Helpers

| Seurat | SeuratPlot |
| --- | --- |
| `+ NoLegend()` | `srt.no_legend(fig)` |
| `+ RotatedAxis()` | `srt.rotated_axis(fig)` |
| `plot$data` | `srt.plot_data(fig)` |
| `scales::hue_pal()(n)` | `srt.hue_pal(n)` |
