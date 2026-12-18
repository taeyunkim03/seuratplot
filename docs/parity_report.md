# Parity report

Date 2026-12-13. SeuratPlot was run with matplotlib 3.11.2 and FreeType 2.14.3. The R references were rendered with FreeType 2.15.0.

## How each plot is checked

Every plot is drawn in R with real Seurat and again with SeuratPlot from the same data, the pbmc3k dataset. The two are then compared at four levels.

1. Text, points and outlines against R's vector output from svglite. Positions are in points. One pixel at 100 dpi is 0.72 points.
2. The plotting area against R's layout on the raster device and on `pdf()`, and the text of the PDF.
3. The colour of every point against R.
4. The rendered PNG against R's PNG from ragg, pixel by pixel, as a mean difference on a scale of 0 to 255.

A plot counts as clean when positions agree within 0.15 points, no colour differs and the mean image difference is under 1.5.

## Result

575 comparisons over 5 R setups. 575 are clean.

The numbers in this table are the worst case of each group, except for the image mean.

| Plots | R setup | Count | Clean | Text | Points | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image mean | Image worst |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Scatter plots | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 24 | 24 | 0.07 | 0.06 | 0.09 | 0.01 | 0.05 | 0.05 | 0 | 0.14 | 0.19 |
| Scatter plots, more options | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 23 | 23 | 0.07 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.20 | 0.37 |
| Summary plots | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 32 | 32 | 0.09 | 0.06 | 0.09 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | 0.24 |
| Heatmap, layouts, blend, stacked and raster violins | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 55 | 55 | 0.14 | 0.07 | 0.07 | 0.01 | 0.05 | 0.07 | 0 | 0.22 | 0.47 |
| Scatter plots | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 24 | 24 | 0.07 | 0.06 | 0.09 | 0.01 | n/a | n/a | 0 | 0.14 | 0.19 |
| Summary plots | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 32 | 32 | 0.09 | 0.06 | 0.09 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | 0.24 |
| Heatmap, layouts, blend, stacked and raster violins | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 55 | 55 | 0.14 | 0.07 | 0.07 | 0.01 | 0.05 | 0.07 | 0 | 0.22 | 0.47 |
| Scatter plots | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 24 | 24 | 0.07 | 0.06 | 0.09 | 0.01 | n/a | n/a | 0 | 0.14 | 0.19 |
| Summary plots | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 32 | 32 | 0.09 | 0.06 | 0.09 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | 0.24 |
| Heatmap, layouts, blend, stacked and raster violins | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 54 | 54 | 0.14 | 0.07 | 0.07 | 0.01 | 0.05 | 0.07 | 0 | 0.23 | 0.47 |
| Scatter plots | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 24 | 24 | 0.07 | 0.06 | 0.09 | 0.01 | n/a | n/a | 0 | 0.15 | 0.22 |
| Summary plots | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 32 | 32 | 0.09 | 0.06 | 0.09 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | 0.25 |
| Heatmap, layouts, blend, stacked and raster violins | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 53 | 53 | 0.14 | 0.07 | 0.07 | 0.01 | 0.05 | 0.07 | 0 | 0.23 | 0.47 |
| Scatter plots | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 24 | 24 | 0.07 | 0.06 | 0.09 | 0.01 | n/a | n/a | 0 | 0.14 | 0.19 |
| Summary plots | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 32 | 32 | 0.09 | 0.06 | 0.09 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | 0.26 |
| Heatmap, layouts, blend, stacked and raster violins | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 55 | 55 | 0.14 | 0.07 | 0.07 | 0.01 | 0.05 | 0.07 | 0 | 0.22 | 0.47 |

Text, Points and Outlines are position errors in points against the SVG. Outlines covers violin and ridge curves and legend key boxes. Colours counts points whose colour differs. Seurat 4.4.0 has one plot less because its `FeatureScatter` has no `split.by`. The second scatter group was only rendered for one setup.

The plotting area is judged against R's layout table for the PNG and the PDF device. The rectangle read from the SVG is not used for the verdict, because in a figure with several panels the two sides do not always pick the same one. Letter shapes in the PNG follow the FreeType version, so the image numbers would be a little lower with the same FreeType on both sides.

## Labels placed with repel

60 more comparisons have labels placed by ggrepel's simulation. That simulation magnifies differences of a thousandth of a point in the width of a text, so these labels land near R's positions and not always on them. They are listed apart and not counted above. In R the stream of random numbers was set with `set.seed` right before each plot.

The largest distance between a label and its place in R has a median of 0.10 points over these plots. 51 of 60 stay under 0.35 points and the worst is 2.47 points.

| Plot | R setup | Texts | Largest label offset | PDF text | Points | Colours | Image |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `dimplot_repel` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 28/28 | 0.10 | 0.01 | 0.01 | 0 | 0.14 |
| `dimplot_repel_celltype` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 19/19 | 0.11 | 0.15 | 0.06 | 0 | 0.49 |
| `dimplot_repel_size` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 27/27 | 0.31 | 0.10 | 0.06 | 0 | 0.47 |
| `dimplot_repel_pca` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 16/16 | 0.07 | 0.13 | 0.06 | 0 | 0.46 |
| `dimplot_repel_box` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 19/19 | 0.07 | 0.08 | 0.06 | 0 | 0.37 |
| `dimplot_repel_crowded` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 16/16 | 0.09 | 0.04 | 0.06 | 0 | 0.43 |
| `dimplot_repel_box_crowded` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 16/16 | 0.74 | 0.66 | 0.06 | 0 | 3.80 |
| `dimplot_repel_split` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 43/43 | 0.10 | 0.10 | 0.01 | 0 | 0.15 |
| `dimplot_repel_multi` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 56/56 | 0.15 | 0.29 | 0.07 | 0 | 0.23 |
| `dimplot_repel_shuffle` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 28/28 | 0.20 | 0.07 | 0.01 | 0 | 0.13 |
| `featureplot_repel` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 25/25 | 0.07 | 0.05 | 0.06 | 0 | 0.16 |
| `featureplot_repel_multi` | Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3 | 51/51 | 2.47 | 0.32 | 0.06 | 0 | 0.29 |
| `dimplot_repel` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 28/28 | 0.10 | 0.01 | 0.01 | 0 | 0.14 |
| `dimplot_repel_celltype` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 19/19 | 0.11 | 0.15 | 0.06 | 0 | 0.49 |
| `dimplot_repel_size` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 27/27 | 0.31 | 0.10 | 0.06 | 0 | 0.47 |
| `dimplot_repel_pca` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 16/16 | 0.07 | 0.13 | 0.06 | 0 | 0.46 |
| `dimplot_repel_box` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 19/19 | 0.07 | 0.08 | 0.06 | 0 | 0.37 |
| `dimplot_repel_crowded` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 16/16 | 0.09 | 0.04 | 0.06 | 0 | 0.43 |
| `dimplot_repel_box_crowded` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 16/16 | 0.74 | 0.66 | 0.06 | 0 | 3.80 |
| `dimplot_repel_split` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 43/43 | 0.10 | 0.10 | 0.01 | 0 | 0.15 |
| `dimplot_repel_multi` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 56/56 | 0.15 | 0.29 | 0.07 | 0 | 0.23 |
| `dimplot_repel_shuffle` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 28/28 | 0.20 | 0.07 | 0.01 | 0 | 0.13 |
| `featureplot_repel` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 25/25 | 0.07 | 0.05 | 0.06 | 0 | 0.16 |
| `featureplot_repel_multi` | Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3 | 51/51 | 2.47 | 0.32 | 0.06 | 0 | 0.29 |
| `dimplot_repel` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 28/28 | 0.10 | 0.01 | 0.01 | 0 | 0.15 |
| `dimplot_repel_celltype` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 19/19 | 0.11 | 0.15 | 0.06 | 0 | 0.50 |
| `dimplot_repel_size` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 27/27 | 0.31 | 0.10 | 0.06 | 0 | 0.47 |
| `dimplot_repel_pca` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 16/16 | 0.07 | 0.13 | 0.06 | 0 | 0.47 |
| `dimplot_repel_box` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 19/19 | 0.07 | 0.08 | 0.06 | 0 | 0.37 |
| `dimplot_repel_crowded` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 16/16 | 0.09 | 0.04 | 0.06 | 0 | 0.43 |
| `dimplot_repel_box_crowded` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 16/16 | 0.74 | 0.66 | 0.06 | 0 | 3.81 |
| `dimplot_repel_split` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 43/43 | 0.10 | 0.10 | 0.01 | 0 | 0.15 |
| `dimplot_repel_multi` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 56/56 | 0.15 | 0.29 | 0.07 | 0 | 0.23 |
| `dimplot_repel_shuffle` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 28/28 | 0.20 | 0.07 | 0.01 | 0 | 0.13 |
| `featureplot_repel` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 25/25 | 0.07 | 0.05 | 0.06 | 0 | 0.16 |
| `featureplot_repel_multi` | Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3 | 51/51 | 2.47 | 0.32 | 0.06 | 0 | 0.29 |
| `dimplot_repel` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 29/29 | 0.03 | 0.00 | 0.02 | 0 | 0.15 |
| `dimplot_repel_celltype` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 20/20 | 0.17 | 0.10 | 0.06 | 0 | 0.66 |
| `dimplot_repel_size` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 28/28 | 0.29 | 1.43 | 0.06 | 0 | 0.34 |
| `dimplot_repel_pca` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 16/16 | 0.08 | 0.06 | 0.06 | 0 | 0.58 |
| `dimplot_repel_box` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 20/20 | 0.13 | 0.07 | 0.06 | 0 | 0.28 |
| `dimplot_repel_crowded` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 16/16 | 0.08 | 0.04 | 0.06 | 0 | 0.38 |
| `dimplot_repel_box_crowded` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 16/16 | 0.50 | 0.09 | 0.06 | 0 | 3.64 |
| `dimplot_repel_split` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 45/45 | 0.10 | 0.08 | 0.02 | 0 | 0.15 |
| `dimplot_repel_multi` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 58/58 | 0.09 | 0.07 | 0.07 | 0 | 0.36 |
| `dimplot_repel_shuffle` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 29/29 | 0.02 | 0.01 | 0.02 | 0 | 0.13 |
| `featureplot_repel` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 27/27 | 0.12 | 0.05 | 0.06 | 0 | 0.19 |
| `featureplot_repel_multi` | Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3 | 55/55 | 0.06 | 0.08 | 0.06 | 0 | 0.32 |
| `dimplot_repel` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 28/28 | 0.10 | 0.01 | 0.01 | 0 | 0.14 |
| `dimplot_repel_celltype` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 19/19 | 0.11 | 0.15 | 0.06 | 0 | 0.49 |
| `dimplot_repel_size` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 27/27 | 0.31 | 0.10 | 0.06 | 0 | 0.47 |
| `dimplot_repel_pca` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 16/16 | 0.07 | 0.13 | 0.06 | 0 | 0.46 |
| `dimplot_repel_box` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 19/19 | 0.07 | 0.08 | 0.06 | 0 | 0.37 |
| `dimplot_repel_crowded` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 16/16 | 0.09 | 0.04 | 0.06 | 0 | 0.43 |
| `dimplot_repel_box_crowded` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 16/16 | 0.74 | 0.66 | 0.06 | 0 | 3.80 |
| `dimplot_repel_split` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 43/43 | 0.10 | 0.10 | 0.01 | 0 | 0.15 |
| `dimplot_repel_multi` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 56/56 | 0.15 | 0.29 | 0.07 | 0 | 0.23 |
| `dimplot_repel_shuffle` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 28/28 | 0.20 | 0.07 | 0.01 | 0 | 0.13 |
| `featureplot_repel` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 25/25 | 0.07 | 0.05 | 0.06 | 0 | 0.16 |
| `featureplot_repel_multi` | Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3 | 51/51 | 2.47 | 0.32 | 0.06 | 0 | 0.29 |

## Every plot

Columns are the same measures for a single plot. Empty cells mean the plot has no such element or no PDF reference.

### Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3

| Plot | Texts | Text | Points | Point pos | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image | Clean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dimplot_default` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `dimplot_label` | 28/28 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.13 | yes |
| `dimplot_celltype` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_celltype_label_nolegend` | 19/19 | 0.07 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `dimplot_pca` | 16/16 | 0.01 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.13 | yes |
| `dimplot_tsne` | 19/19 | 0.01 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.17 | yes |
| `dimplot_highlight` | 12/12 | 0.03 | 2640/2640 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.09 | yes |
| `dimplot_cols` | 13/13 | 0.07 | 2640/2640 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.12 | yes |
| `dimplot_ptsize2` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.09 | yes |
| `dimplot_wide` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_small` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dimplot_labelbox` | 28/28 | 0.03 | 2647/2647 | 0.01 | 0.09 | 0.01 | 0.00 | 0.00 | 0 | 0.14 | yes |
| `dimplot_order` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `featureplot_ms4a1` | 17/17 | 0.06 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_lyz_order` | 16/16 | 0.06 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `featureplot_cutoff` | 14/14 | 0.06 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_ncount` | 16/16 | 0.07 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `featureplot_cols` | 18/18 | 0.06 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_label` | 25/25 | 0.06 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featurescatter_genes` | 22/22 | 0.06 | 2647/2647 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.10 | yes |
| `featurescatter_meta` | 21/21 | 0.06 | 2647/2647 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featurescatter_celltype` | 20/20 | 0.06 | 2646/2646 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `elbowplot_default` | 12/12 | 0.04 | 20/20 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.08 | yes |
| `elbowplot_50` | 14/14 | 0.04 | 50/50 | 0.01 |  | 0.01 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `dimplot_fine` | 46/46 | 0.05 | 2673/2673 | 0.06 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_fine_label` | 46/46 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.23 | yes |
| `dimplot_na` | 20/20 | 0.05 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_letters` | 16/16 | 0.05 | 2643/2643 | 0.06 |  | 0.01 |  |  | 0 | 0.11 | yes |
| `dimplot_shuffle` | 45/45 | 0.03 | 2673/2673 | 0.01 |  | 0.01 |  |  | 0 | 0.26 | yes |
| `dimplot_alpha` | 45/45 | 0.03 | 2673/2673 | 0.01 |  | 0.01 |  |  | 0 | 0.36 | yes |
| `dimplot_named_cols` | 13/13 | 0.07 | 2640/2640 | 0.06 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_brewer` | 45/45 | 0.03 | 973/973 | 0.01 |  | 0.01 |  |  | 0 | 0.21 | yes |
| `dimplot_polychrome` | 45/45 | 0.03 | 2673/2673 | 0.01 |  | 0.01 |  |  | 0 | 0.25 | yes |
| `dimplot_pca23` | 44/44 | 0.01 | 2673/2673 | 0.01 |  | 0.01 |  |  | 0 | 0.23 | yes |
| `dimplot_order_true` | 45/45 | 0.03 | 2673/2673 | 0.01 |  | 0.01 |  |  | 0 | 0.25 | yes |
| `featureplot_pc1` | 14/14 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_three_cols` | 17/17 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_alpha` | 16/16 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.21 | yes |
| `featurescatter_shuffle` | 13/13 | 0.04 | 2640/2640 | 0.06 |  | 0.01 |  |  | 0 | 0.10 | yes |
| `featurescatter_nocor` | 43/43 | 0.06 | 2673/2673 | 0.06 |  | 0.01 |  |  | 0 | 0.20 | yes |
| `elbowplot_variance` | 10/10 | 0.07 | 20/20 | 0.02 |  | 0.01 |  |  | 0 | 0.11 | yes |
| `elbowplot_cumulative` | 10/10 | 0.05 | 30/30 | 0.02 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `raster_dimplot` | 22/22 | 0.03 | 12/12 | 0.01 |  | 0.01 |  |  | 0 | 0.33 | yes |
| `raster_dimplot_pt2` | 34/34 | 0.03 | 12/12 | 0.01 |  | 0.01 |  |  | 0 | 0.27 | yes |
| `raster_featureplot` | 16/16 | 0.05 | 0/0 |  |  | 0.01 |  |  | 0 | 0.17 | yes |
| `bigvector_dimplot` | 22/22 | 0.03 | 150012/150012 | 0.01 |  | 0.01 |  |  | 0 | 0.37 | yes |
| `raster_vlnplot` | 30/30 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `dotplot_default` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_celltype_rotated` | 29/29 | 0.04 | 77/77 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_cols` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_noscale` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_limits` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_dotmin` | 29/29 | 0.04 | 45/45 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_cluster` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_brewer` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_scaleby_size` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_idents` | 26/26 | 0.04 | 40/40 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_split` | 33/33 | 0.04 | 149/149 | 0.03 |  | 0.01 | 0.00 | 0.00 | 0 | 0.23 | yes |
| `dotplot_grouped` | 31/31 | 0.04 | 69/69 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `dotplot_few` | 23/23 | 0.04 | 31/31 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `vlnplot_default` | 26/26 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.12 | yes |
| `vlnplot_nopts` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_celltype` | 23/23 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.23 | yes |
| `vlnplot_meta` | 23/23 | 0.07 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_log` | 23/23 | 0.09 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.03 | 0 | 0.08 | yes |
| `vlnplot_cols` | 11/11 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `vlnplot_ymax_adjust` | 25/25 | 0.06 | 0/0 |  | 0.05 | 0.01 | 0.05 | 0.05 | 0 | 0.11 | yes |
| `vlnplot_sort` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_idents` | 13/13 | 0.06 | 1641/1641 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `vlnplot_nolegend` | 16/16 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `vlnplot_splitplot` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `vlnplot_split_pts` | 17/17 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `ridgeplot_default` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.21 | yes |
| `ridgeplot_celltype` | 24/24 | 0.08 | 0/0 |  | 0.09 | 0.01 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_meta_cols` | 25/25 | 0.08 | 0/0 |  | 0.08 | 0.00 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_sort_ymax` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_log` | 23/23 | 0.08 | 0/0 |  | 0.07 | 0.00 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_idents_nolegend` | 12/12 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.18 | yes |
| `doheatmap_default` | 39/39 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_celltype` | 37/37 | 0.04 | 8/8 | 0.00 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolabel` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_nobar` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolines` | 38/38 | 0.04 | 8/8 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_data` | 40/40 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_options` | 41/41 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_cells_nolegend` | 15/15 | 0.01 | 0/0 |  |  | 0.00 | 0.00 | 0.00 | 0 | 0.03 | yes |
| `vlnplot_multi3` | 51/51 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.21 | yes |
| `vlnplot_multi4_ncol2` | 67/67 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_multi_meta` | 28/28 | 0.09 | 5276/5276 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `ridgeplot_multi2` | 33/33 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.29 | yes |
| `dimplot_multi_group` | 39/39 | 0.10 | 5293/5293 | 0.07 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_multi_group_ncol1` | 33/33 | 0.10 | 5287/5287 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_split` | 25/25 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.02 | 0 | 0.13 | yes |
| `dimplot_split_label` | 33/33 | 0.09 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `dimplot_split_ncol3` | 43/43 | 0.03 | 2647/2647 | 0.02 |  | 0.01 | 0.00 | 0.02 | 0 | 0.15 | yes |
| `featureplot_multi2` | 34/34 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi4` | 68/68 | 0.06 | 10552/10552 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.26 | yes |
| `featureplot_multi3_ncol3` | 50/50 | 0.07 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `featureplot_multi7` | 117/117 | 0.07 | 18466/18466 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.27 | yes |
| `featureplot_keepscale_all` | 32/32 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split` | 25/25 | 0.07 | 2638/2638 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.12 | yes |
| `featureplot_split2` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_blend_options` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featurescatter_multi_group` | 41/41 | 0.06 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.21 | yes |
| `dimplot_multi_group_split` | 51/51 | 0.10 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `featureplot_split_label_cutoff` | 125/125 | 0.07 | 7914/7914 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi_cutoffs` | 33/33 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split_keepscale_null` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_split_keepscale_all` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend_order_label` | 75/75 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `doheatmap_multi_group` | 50/50 | 0.04 | 11/11 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `vlnplot_multi_split` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `vlnplot_stack` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.29 | yes |
| `vlnplot_stack_flip` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_ident` | 16/16 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stack_samey` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_stack_flip_meta` | 19/19 | 0.03 | 0/0 |  | 0.03 | 0.01 | 0.00 | 0.00 | 0 | 0.47 | yes |
| `vlnplot_stack_idents` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.32 | yes |
| `vlnplot_stack_flip_cols` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.46 | yes |
| `vlnplot_stack_cols_feature` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.32 | yes |
| `vlnplot_stack_flip_nonoise` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_raster` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.18 | yes |
| `vlnplot_raster_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_raster_dpi` | 26/26 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `vlnplot_raster_multi` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.25 | yes |
| `vlnplot_stacksplit` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.39 | yes |
| `vlnplot_stacksplit_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_half_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stacksplit_cols` | 19/19 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_interaction` | 15/15 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.34 | yes |
| `vlnplot_stacksplit_samey` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `featurescatter_split` | 26/26 | 0.09 | 2647/2647 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.18 | yes |

### Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3

| Plot | Texts | Text | Points | Point pos | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image | Clean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dimplot_default` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dimplot_label` | 28/28 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_celltype` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_celltype_label_nolegend` | 19/19 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_pca` | 16/16 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_tsne` | 19/19 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_highlight` | 12/12 | 0.03 | 2640/2640 | 0.01 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_cols` | 13/13 | 0.07 | 2640/2640 | 0.06 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dimplot_ptsize2` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_wide` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_small` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `dimplot_labelbox` | 28/28 | 0.03 | 2647/2647 | 0.01 | 0.09 | 0.01 |  |  | 0 | 0.14 | yes |
| `dimplot_order` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `featureplot_ms4a1` | 17/17 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featureplot_lyz_order` | 16/16 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_cutoff` | 14/14 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featureplot_ncount` | 16/16 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_cols` | 18/18 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featureplot_label` | 25/25 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featurescatter_genes` | 22/22 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.10 | yes |
| `featurescatter_meta` | 21/21 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featurescatter_celltype` | 20/20 | 0.06 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.19 | yes |
| `elbowplot_default` | 12/12 | 0.04 | 20/20 | 0.01 |  | 0.01 |  |  | 0 | 0.08 | yes |
| `elbowplot_50` | 14/14 | 0.04 | 50/50 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dotplot_default` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_celltype_rotated` | 29/29 | 0.04 | 77/77 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_cols` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_noscale` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_limits` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_dotmin` | 29/29 | 0.04 | 45/45 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_cluster` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_brewer` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_scaleby_size` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_idents` | 26/26 | 0.04 | 40/40 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_split` | 33/33 | 0.04 | 149/149 | 0.03 |  | 0.01 | 0.00 | 0.00 | 0 | 0.23 | yes |
| `dotplot_grouped` | 31/31 | 0.04 | 69/69 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `dotplot_few` | 23/23 | 0.04 | 31/31 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `vlnplot_default` | 26/26 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.12 | yes |
| `vlnplot_nopts` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_celltype` | 23/23 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.23 | yes |
| `vlnplot_meta` | 23/23 | 0.07 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.14 | yes |
| `vlnplot_log` | 23/23 | 0.09 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.03 | 0 | 0.08 | yes |
| `vlnplot_cols` | 11/11 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `vlnplot_ymax_adjust` | 25/25 | 0.06 | 0/0 |  | 0.05 | 0.01 | 0.05 | 0.05 | 0 | 0.10 | yes |
| `vlnplot_sort` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_idents` | 13/13 | 0.06 | 1641/1641 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.17 | yes |
| `vlnplot_nolegend` | 16/16 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `vlnplot_splitplot` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `vlnplot_split_pts` | 17/17 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.18 | yes |
| `ridgeplot_default` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.21 | yes |
| `ridgeplot_celltype` | 24/24 | 0.08 | 0/0 |  | 0.09 | 0.01 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_meta_cols` | 25/25 | 0.08 | 0/0 |  | 0.08 | 0.00 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_sort_ymax` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_log` | 23/23 | 0.08 | 0/0 |  | 0.07 | 0.00 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_idents_nolegend` | 12/12 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.18 | yes |
| `doheatmap_default` | 39/39 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_celltype` | 37/37 | 0.04 | 8/8 | 0.00 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolabel` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_nobar` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `doheatmap_nolines` | 38/38 | 0.04 | 8/8 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.13 | yes |
| `doheatmap_data` | 40/40 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_options` | 41/41 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.17 | yes |
| `doheatmap_cells_nolegend` | 15/15 | 0.01 | 0/0 |  |  | 0.00 | 0.00 | 0.00 | 0 | 0.03 | yes |
| `vlnplot_multi3` | 51/51 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.21 | yes |
| `vlnplot_multi4_ncol2` | 67/67 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_multi_meta` | 28/28 | 0.09 | 5276/5276 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `ridgeplot_multi2` | 33/33 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.29 | yes |
| `dimplot_multi_group` | 39/39 | 0.10 | 5293/5293 | 0.07 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_multi_group_ncol1` | 33/33 | 0.10 | 5287/5287 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_split` | 25/25 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.02 | 0 | 0.13 | yes |
| `dimplot_split_label` | 33/33 | 0.09 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `dimplot_split_ncol3` | 43/43 | 0.03 | 2647/2647 | 0.02 |  | 0.01 | 0.00 | 0.02 | 0 | 0.15 | yes |
| `featureplot_multi2` | 34/34 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi4` | 68/68 | 0.06 | 10552/10552 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.26 | yes |
| `featureplot_multi3_ncol3` | 50/50 | 0.07 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `featureplot_multi7` | 117/117 | 0.07 | 18466/18466 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.27 | yes |
| `featureplot_keepscale_all` | 32/32 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split` | 25/25 | 0.07 | 2638/2638 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.11 | yes |
| `featureplot_split2` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_blend_options` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featurescatter_multi_group` | 41/41 | 0.06 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.21 | yes |
| `dimplot_multi_group_split` | 51/51 | 0.10 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `featureplot_split_label_cutoff` | 125/125 | 0.07 | 7914/7914 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi_cutoffs` | 33/33 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split_keepscale_null` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_split_keepscale_all` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend_order_label` | 75/75 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `doheatmap_multi_group` | 50/50 | 0.04 | 11/11 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `vlnplot_multi_split` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `vlnplot_stack` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.29 | yes |
| `vlnplot_stack_flip` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.34 | yes |
| `vlnplot_stack_flip_ident` | 16/16 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stack_samey` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_stack_flip_meta` | 19/19 | 0.03 | 0/0 |  | 0.03 | 0.01 | 0.00 | 0.00 | 0 | 0.47 | yes |
| `vlnplot_stack_idents` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_cols` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.45 | yes |
| `vlnplot_stack_cols_feature` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_nonoise` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_raster` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `vlnplot_raster_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `vlnplot_raster_dpi` | 26/26 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `vlnplot_raster_multi` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.22 | yes |
| `vlnplot_stacksplit` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.40 | yes |
| `vlnplot_stacksplit_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_half_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stacksplit_cols` | 19/19 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_interaction` | 15/15 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_samey` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `featurescatter_split` | 26/26 | 0.09 | 2647/2647 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.18 | yes |

### Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3

| Plot | Texts | Text | Points | Point pos | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image | Clean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dimplot_default` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_label` | 28/28 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_celltype` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_celltype_label_nolegend` | 19/19 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `dimplot_pca` | 16/16 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_tsne` | 19/19 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_highlight` | 12/12 | 0.03 | 2640/2640 | 0.01 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_cols` | 13/13 | 0.07 | 2640/2640 | 0.06 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dimplot_ptsize2` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_wide` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_small` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `dimplot_labelbox` | 28/28 | 0.03 | 2647/2647 | 0.01 | 0.09 | 0.01 |  |  | 0 | 0.14 | yes |
| `dimplot_order` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `featureplot_ms4a1` | 17/17 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featureplot_lyz_order` | 16/16 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_cutoff` | 14/14 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `featureplot_ncount` | 16/16 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_cols` | 18/18 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featureplot_label` | 25/25 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featurescatter_genes` | 22/22 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.10 | yes |
| `featurescatter_meta` | 21/21 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featurescatter_celltype` | 20/20 | 0.06 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.19 | yes |
| `elbowplot_default` | 12/12 | 0.04 | 20/20 | 0.01 |  | 0.01 |  |  | 0 | 0.08 | yes |
| `elbowplot_50` | 14/14 | 0.04 | 50/50 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dotplot_default` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_celltype_rotated` | 29/29 | 0.04 | 77/77 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_cols` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_noscale` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_limits` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_dotmin` | 29/29 | 0.04 | 45/45 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_cluster` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_brewer` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_scaleby_size` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_idents` | 26/26 | 0.04 | 40/40 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_split` | 33/33 | 0.04 | 149/149 | 0.03 |  | 0.01 | 0.00 | 0.00 | 0 | 0.23 | yes |
| `dotplot_grouped` | 31/31 | 0.04 | 69/69 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `dotplot_few` | 23/23 | 0.04 | 31/31 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `vlnplot_default` | 26/26 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.12 | yes |
| `vlnplot_nopts` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_celltype` | 23/23 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.23 | yes |
| `vlnplot_meta` | 23/23 | 0.07 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.14 | yes |
| `vlnplot_log` | 23/23 | 0.09 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.03 | 0 | 0.08 | yes |
| `vlnplot_cols` | 11/11 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `vlnplot_ymax_adjust` | 25/25 | 0.06 | 0/0 |  | 0.05 | 0.01 | 0.05 | 0.05 | 0 | 0.10 | yes |
| `vlnplot_sort` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_idents` | 13/13 | 0.06 | 1641/1641 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.17 | yes |
| `vlnplot_nolegend` | 16/16 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `vlnplot_splitplot` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `vlnplot_split_pts` | 17/17 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.18 | yes |
| `ridgeplot_default` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.21 | yes |
| `ridgeplot_celltype` | 24/24 | 0.08 | 0/0 |  | 0.09 | 0.01 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_meta_cols` | 25/25 | 0.08 | 0/0 |  | 0.08 | 0.00 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_sort_ymax` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_log` | 23/23 | 0.08 | 0/0 |  | 0.07 | 0.00 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_idents_nolegend` | 12/12 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.18 | yes |
| `doheatmap_default` | 39/39 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_celltype` | 37/37 | 0.04 | 8/8 | 0.00 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolabel` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_nobar` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `doheatmap_nolines` | 38/38 | 0.04 | 8/8 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.13 | yes |
| `doheatmap_data` | 40/40 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_options` | 41/41 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.17 | yes |
| `doheatmap_cells_nolegend` | 15/15 | 0.01 | 0/0 |  |  | 0.00 | 0.00 | 0.00 | 0 | 0.03 | yes |
| `vlnplot_multi3` | 51/51 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.21 | yes |
| `vlnplot_multi4_ncol2` | 67/67 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_multi_meta` | 28/28 | 0.09 | 5276/5276 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `ridgeplot_multi2` | 33/33 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.29 | yes |
| `dimplot_multi_group` | 39/39 | 0.10 | 5293/5293 | 0.07 |  | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `dimplot_multi_group_ncol1` | 33/33 | 0.10 | 5287/5287 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_split` | 25/25 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.02 | 0 | 0.13 | yes |
| `dimplot_split_label` | 33/33 | 0.09 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `dimplot_split_ncol3` | 43/43 | 0.03 | 2647/2647 | 0.02 |  | 0.01 | 0.00 | 0.02 | 0 | 0.16 | yes |
| `featureplot_multi2` | 34/34 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_multi4` | 68/68 | 0.06 | 10552/10552 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.27 | yes |
| `featureplot_multi3_ncol3` | 50/50 | 0.07 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `featureplot_multi7` | 117/117 | 0.07 | 18466/18466 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.27 | yes |
| `featureplot_keepscale_all` | 32/32 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split` | 25/25 | 0.07 | 2638/2638 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.12 | yes |
| `featureplot_split2` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_blend_options` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featurescatter_multi_group` | 41/41 | 0.06 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.21 | yes |
| `dimplot_multi_group_split` | 51/51 | 0.10 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `featureplot_split_label_cutoff` | 125/125 | 0.07 | 7914/7914 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi_cutoffs` | 33/33 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.20 | yes |
| `featureplot_split_keepscale_null` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_split_keepscale_all` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend_order_label` | 75/75 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `doheatmap_multi_group` | 50/50 | 0.04 | 11/11 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `vlnplot_multi_split` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `vlnplot_stack` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.29 | yes |
| `vlnplot_stack_flip` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.34 | yes |
| `vlnplot_stack_flip_ident` | 16/16 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stack_samey` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_stack_flip_meta` | 19/19 | 0.03 | 0/0 |  | 0.03 | 0.01 | 0.00 | 0.00 | 0 | 0.47 | yes |
| `vlnplot_stack_idents` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_cols` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.45 | yes |
| `vlnplot_stack_cols_feature` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_nonoise` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_raster` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.42 | yes |
| `vlnplot_raster_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.30 | yes |
| `vlnplot_raster_multi` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.43 | yes |
| `vlnplot_stacksplit` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.40 | yes |
| `vlnplot_stacksplit_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_half_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_cols` | 19/19 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_interaction` | 15/15 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_samey` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `featurescatter_split` | 26/26 | 0.09 | 2647/2647 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.18 | yes |

### Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3

| Plot | Texts | Text | Points | Point pos | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image | Clean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dimplot_default` | 20/20 | 0.01 | 2647/2647 | 0.02 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_label` | 29/29 | 0.01 | 2647/2647 | 0.02 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_celltype` | 20/20 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_celltype_label_nolegend` | 20/20 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `dimplot_pca` | 16/16 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_tsne` | 19/19 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_highlight` | 13/13 | 0.01 | 2640/2640 | 0.02 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_cols` | 14/14 | 0.07 | 2640/2640 | 0.06 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dimplot_ptsize2` | 20/20 | 0.01 | 2647/2647 | 0.02 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_wide` | 20/20 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_small` | 20/20 | 0.01 | 2647/2647 | 0.02 |  | 0.01 |  |  | 0 | 0.19 | yes |
| `dimplot_labelbox` | 29/29 | 0.01 | 2647/2647 | 0.02 | 0.09 | 0.01 |  |  | 0 | 0.14 | yes |
| `dimplot_order` | 20/20 | 0.01 | 2647/2647 | 0.02 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `featureplot_ms4a1` | 19/19 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `featureplot_lyz_order` | 18/18 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featureplot_cutoff` | 16/16 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featureplot_ncount` | 18/18 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.19 | yes |
| `featureplot_cols` | 20/20 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.22 | yes |
| `featureplot_label` | 27/27 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `featurescatter_genes` | 22/22 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.10 | yes |
| `featurescatter_meta` | 21/21 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featurescatter_celltype` | 20/20 | 0.06 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.19 | yes |
| `elbowplot_default` | 12/12 | 0.04 | 20/20 | 0.01 |  | 0.01 |  |  | 0 | 0.08 | yes |
| `elbowplot_50` | 14/14 | 0.04 | 50/50 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dotplot_default` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_celltype_rotated` | 32/32 | 0.04 | 77/77 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.25 | yes |
| `dotplot_cols` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_noscale` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_limits` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_dotmin` | 29/29 | 0.04 | 45/45 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.17 | yes |
| `dotplot_cluster` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_brewer` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_scaleby_size` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_idents` | 26/26 | 0.04 | 40/40 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_split` | 33/33 | 0.04 | 149/149 | 0.03 |  | 0.01 | 0.00 | 0.00 | 0 | 0.23 | yes |
| `dotplot_grouped` | 34/34 | 0.04 | 69/69 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.21 | yes |
| `dotplot_few` | 23/23 | 0.04 | 31/31 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `vlnplot_default` | 26/26 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.12 | yes |
| `vlnplot_nopts` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_celltype` | 23/23 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.23 | yes |
| `vlnplot_meta` | 23/23 | 0.07 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.14 | yes |
| `vlnplot_log` | 23/23 | 0.09 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.03 | 0 | 0.08 | yes |
| `vlnplot_cols` | 11/11 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `vlnplot_ymax_adjust` | 25/25 | 0.06 | 0/0 |  | 0.05 | 0.01 | 0.05 | 0.05 | 0 | 0.10 | yes |
| `vlnplot_sort` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_idents` | 13/13 | 0.06 | 1641/1641 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.17 | yes |
| `vlnplot_nolegend` | 16/16 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `vlnplot_splitplot` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `vlnplot_split_pts` | 17/17 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.18 | yes |
| `ridgeplot_default` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.21 | yes |
| `ridgeplot_celltype` | 24/24 | 0.08 | 0/0 |  | 0.09 | 0.01 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_meta_cols` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.00 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_sort_ymax` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_log` | 23/23 | 0.08 | 0/0 |  | 0.07 | 0.00 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_idents_nolegend` | 12/12 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.18 | yes |
| `doheatmap_default` | 39/39 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_celltype` | 37/37 | 0.04 | 8/8 | 0.00 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolabel` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_nobar` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `doheatmap_nolines` | 38/38 | 0.04 | 8/8 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.13 | yes |
| `doheatmap_data` | 40/40 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_options` | 41/41 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.17 | yes |
| `doheatmap_cells_nolegend` | 15/15 | 0.01 | 0/0 |  |  | 0.00 | 0.00 | 0.00 | 0 | 0.03 | yes |
| `vlnplot_multi3` | 51/51 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.21 | yes |
| `vlnplot_multi4_ncol2` | 67/67 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_multi_meta` | 28/28 | 0.09 | 5276/5276 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `ridgeplot_multi2` | 33/33 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.29 | yes |
| `dimplot_multi_group` | 41/41 | 0.10 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `dimplot_multi_group_ncol1` | 35/35 | 0.10 | 5287/5287 | 0.07 |  | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `dimplot_split` | 27/27 | 0.03 | 2647/2647 | 0.02 |  | 0.01 | 0.00 | 0.02 | 0 | 0.13 | yes |
| `dimplot_split_label` | 35/35 | 0.09 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.21 | yes |
| `dimplot_split_ncol3` | 46/46 | 0.03 | 2647/2647 | 0.02 |  | 0.01 | 0.00 | 0.02 | 0 | 0.15 | yes |
| `featureplot_multi2` | 38/38 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_multi4` | 76/76 | 0.06 | 10552/10552 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.28 | yes |
| `featureplot_multi3_ncol3` | 56/56 | 0.06 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.26 | yes |
| `featureplot_multi7` | 131/131 | 0.07 | 18466/18466 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.27 | yes |
| `featureplot_keepscale_all` | 36/36 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split` | 29/29 | 0.07 | 2638/2638 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.12 | yes |
| `featureplot_split2` | 56/56 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_blend` | 54/54 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `featureplot_blend_options` | 54/54 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `featurescatter_multi_group` | 41/41 | 0.06 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.21 | yes |
| `dimplot_multi_group_split` | 55/55 | 0.10 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `featureplot_split_label_cutoff` | 137/137 | 0.08 | 7914/7914 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.20 | yes |
| `featureplot_multi_cutoffs` | 37/37 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.20 | yes |
| `featureplot_split_keepscale_null` | 56/56 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_split_keepscale_all` | 56/56 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_blend_order_label` | 81/81 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `doheatmap_multi_group` | 50/50 | 0.04 | 11/11 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `vlnplot_multi_split` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `vlnplot_stack` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.28 | yes |
| `vlnplot_stack_flip` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.34 | yes |
| `vlnplot_stack_flip_ident` | 16/16 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stack_samey` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_stack_flip_meta` | 19/19 | 0.03 | 0/0 |  | 0.03 | 0.01 | 0.00 | 0.00 | 0 | 0.47 | yes |
| `vlnplot_stack_idents` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.32 | yes |
| `vlnplot_stack_flip_cols` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.45 | yes |
| `vlnplot_stack_cols_feature` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_nonoise` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_raster` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.27 | yes |
| `vlnplot_raster_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.24 | yes |
| `vlnplot_raster_multi` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.30 | yes |
| `vlnplot_stacksplit` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.40 | yes |
| `vlnplot_stacksplit_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_half_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_cols` | 19/19 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_interaction` | 15/15 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_samey` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |

### Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3

| Plot | Texts | Text | Points | Point pos | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image | Clean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dimplot_default` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dimplot_label` | 28/28 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_celltype` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_celltype_label_nolegend` | 19/19 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_pca` | 16/16 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.13 | yes |
| `dimplot_tsne` | 19/19 | 0.01 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.17 | yes |
| `dimplot_highlight` | 12/12 | 0.03 | 2640/2640 | 0.01 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_cols` | 13/13 | 0.07 | 2640/2640 | 0.06 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dimplot_ptsize2` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.09 | yes |
| `dimplot_wide` | 19/19 | 0.07 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.15 | yes |
| `dimplot_small` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `dimplot_labelbox` | 28/28 | 0.03 | 2647/2647 | 0.01 | 0.09 | 0.01 |  |  | 0 | 0.14 | yes |
| `dimplot_order` | 19/19 | 0.03 | 2647/2647 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `featureplot_ms4a1` | 17/17 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featureplot_lyz_order` | 16/16 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_cutoff` | 14/14 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featureplot_ncount` | 16/16 | 0.07 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.16 | yes |
| `featureplot_cols` | 18/18 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featureplot_label` | 25/25 | 0.06 | 2638/2638 | 0.06 |  | 0.01 |  |  | 0 | 0.14 | yes |
| `featurescatter_genes` | 22/22 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.10 | yes |
| `featurescatter_meta` | 21/21 | 0.06 | 2647/2647 | 0.06 |  | 0.01 |  |  | 0 | 0.18 | yes |
| `featurescatter_celltype` | 20/20 | 0.06 | 2646/2646 | 0.06 |  | 0.01 |  |  | 0 | 0.19 | yes |
| `elbowplot_default` | 12/12 | 0.04 | 20/20 | 0.01 |  | 0.01 |  |  | 0 | 0.08 | yes |
| `elbowplot_50` | 14/14 | 0.04 | 50/50 | 0.01 |  | 0.01 |  |  | 0 | 0.12 | yes |
| `dotplot_default` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_celltype_rotated` | 29/29 | 0.04 | 77/77 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_cols` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_noscale` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_limits` | 31/31 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_dotmin` | 29/29 | 0.04 | 45/45 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_cluster` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_brewer` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_scaleby_size` | 30/30 | 0.04 | 86/86 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.18 | yes |
| `dotplot_idents` | 26/26 | 0.04 | 40/40 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `dotplot_split` | 33/33 | 0.04 | 149/149 | 0.03 |  | 0.01 | 0.00 | 0.00 | 0 | 0.23 | yes |
| `dotplot_grouped` | 31/31 | 0.04 | 69/69 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.20 | yes |
| `dotplot_few` | 23/23 | 0.04 | 31/31 | 0.04 |  | 0.01 | 0.00 | 0.00 | 0 | 0.24 | yes |
| `vlnplot_default` | 26/26 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.12 | yes |
| `vlnplot_nopts` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_celltype` | 23/23 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.23 | yes |
| `vlnplot_meta` | 23/23 | 0.07 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_log` | 23/23 | 0.09 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.03 | 0 | 0.08 | yes |
| `vlnplot_cols` | 11/11 | 0.06 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.16 | yes |
| `vlnplot_ymax_adjust` | 25/25 | 0.06 | 0/0 |  | 0.05 | 0.01 | 0.05 | 0.05 | 0 | 0.11 | yes |
| `vlnplot_sort` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.11 | yes |
| `vlnplot_idents` | 13/13 | 0.06 | 1641/1641 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `vlnplot_nolegend` | 16/16 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.13 | yes |
| `vlnplot_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.16 | yes |
| `vlnplot_splitplot` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `vlnplot_split_pts` | 17/17 | 0.05 | 2638/2638 | 0.06 | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `ridgeplot_default` | 25/25 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.21 | yes |
| `ridgeplot_celltype` | 24/24 | 0.08 | 0/0 |  | 0.09 | 0.01 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_meta_cols` | 25/25 | 0.08 | 0/0 |  | 0.08 | 0.00 | 0.04 | 0.05 | 0 | 0.22 | yes |
| `ridgeplot_sort_ymax` | 27/27 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.26 | yes |
| `ridgeplot_log` | 23/23 | 0.08 | 0/0 |  | 0.07 | 0.00 | 0.04 | 0.05 | 0 | 0.23 | yes |
| `ridgeplot_idents_nolegend` | 12/12 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.18 | yes |
| `doheatmap_default` | 39/39 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_celltype` | 37/37 | 0.04 | 8/8 | 0.00 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolabel` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.11 | yes |
| `doheatmap_nobar` | 30/30 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `doheatmap_nolines` | 38/38 | 0.04 | 8/8 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_data` | 40/40 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_options` | 41/41 | 0.04 | 9/9 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.12 | yes |
| `doheatmap_cells_nolegend` | 15/15 | 0.01 | 0/0 |  |  | 0.00 | 0.00 | 0.00 | 0 | 0.03 | yes |
| `vlnplot_multi3` | 51/51 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.21 | yes |
| `vlnplot_multi4_ncol2` | 67/67 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_multi_meta` | 28/28 | 0.09 | 5276/5276 | 0.06 | 0.06 | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `ridgeplot_multi2` | 33/33 | 0.08 | 0/0 |  | 0.07 | 0.01 | 0.04 | 0.05 | 0 | 0.29 | yes |
| `dimplot_multi_group` | 39/39 | 0.10 | 5293/5293 | 0.07 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_multi_group_ncol1` | 33/33 | 0.10 | 5287/5287 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.15 | yes |
| `dimplot_split` | 25/25 | 0.03 | 2647/2647 | 0.01 |  | 0.01 | 0.00 | 0.02 | 0 | 0.13 | yes |
| `dimplot_split_label` | 33/33 | 0.09 | 2638/2638 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `dimplot_split_ncol3` | 43/43 | 0.03 | 2647/2647 | 0.02 |  | 0.01 | 0.00 | 0.02 | 0 | 0.15 | yes |
| `featureplot_multi2` | 34/34 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi4` | 68/68 | 0.06 | 10552/10552 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.26 | yes |
| `featureplot_multi3_ncol3` | 50/50 | 0.07 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.25 | yes |
| `featureplot_multi7` | 117/117 | 0.07 | 18466/18466 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.27 | yes |
| `featureplot_keepscale_all` | 32/32 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split` | 25/25 | 0.07 | 2638/2638 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.12 | yes |
| `featureplot_split2` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.15 | yes |
| `featureplot_blend_options` | 48/48 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featurescatter_multi_group` | 41/41 | 0.06 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.04 | 0 | 0.21 | yes |
| `dimplot_multi_group_split` | 51/51 | 0.10 | 5293/5293 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.19 | yes |
| `featureplot_split_label_cutoff` | 125/125 | 0.07 | 7914/7914 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.18 | yes |
| `featureplot_multi_cutoffs` | 33/33 | 0.06 | 5276/5276 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.19 | yes |
| `featureplot_split_keepscale_null` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_split_keepscale_all` | 48/48 | 0.07 | 5276/5276 | 0.07 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `featureplot_blend_order_label` | 75/75 | 0.14 | 7914/7914 | 0.06 |  | 0.01 | 0.05 | 0.05 | 0 | 0.14 | yes |
| `doheatmap_multi_group` | 50/50 | 0.04 | 11/11 | 0.03 |  | 0.00 | 0.00 | 0.00 | 0 | 0.15 | yes |
| `vlnplot_multi_split` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.19 | yes |
| `vlnplot_stack` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.29 | yes |
| `vlnplot_stack_flip` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stack_flip_ident` | 16/16 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stack_samey` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_stack_flip_meta` | 19/19 | 0.03 | 0/0 |  | 0.03 | 0.01 | 0.00 | 0.00 | 0 | 0.47 | yes |
| `vlnplot_stack_idents` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.32 | yes |
| `vlnplot_stack_flip_cols` | 26/26 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.46 | yes |
| `vlnplot_stack_cols_feature` | 20/20 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.32 | yes |
| `vlnplot_stack_flip_nonoise` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.31 | yes |
| `vlnplot_raster` | 25/25 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.18 | yes |
| `vlnplot_raster_split` | 17/17 | 0.05 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.20 | yes |
| `vlnplot_raster_dpi` | 26/26 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.17 | yes |
| `vlnplot_raster_multi` | 33/33 | 0.06 | 0/0 |  | 0.06 | 0.01 | 0.05 | 0.04 | 0 | 0.25 | yes |
| `vlnplot_stacksplit` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.39 | yes |
| `vlnplot_stacksplit_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.36 | yes |
| `vlnplot_stacksplit_half_flip` | 18/18 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.37 | yes |
| `vlnplot_stacksplit_cols` | 19/19 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `vlnplot_stacksplit_interaction` | 15/15 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.34 | yes |
| `vlnplot_stacksplit_samey` | 17/17 | 0.03 | 0/0 |  | 0.02 | 0.01 | 0.00 | 0.00 | 0 | 0.33 | yes |
| `featurescatter_split` | 26/26 | 0.09 | 2647/2647 | 0.06 |  | 0.01 | 0.05 | 0.07 | 0 | 0.18 | yes |
