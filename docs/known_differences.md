# Known differences from Seurat

This is the full list of places where SeuratPlot does not do what Seurat does, the Seurat slips it copies on purpose, and what is not built.

## Behaviour that differs

**Labels**

- `repel=True` places labels the way ggrepel does, but not always on the same pixel. ggrepel starts from R's random numbers and lets the labels push each other around. SeuratPlot runs the same simulation with the same random numbers. The simulation magnifies differences of a thousandth of a point in the width of a text, so labels usually land within a third of a point of R's and now and then a few points away when two labels push against each other.
- R takes those random numbers from wherever its random stream stands when the plot is printed, so R itself gives another layout on every run. SeuratPlot gives the layout R shows after `set.seed(seed)` was called right before the plot was made and printed. With `shuffle=True` in `dim_plot` Seurat sets the seed itself, and no `set.seed` is needed for the two to agree.
- The short lines from labels to their points follow ggrepel 0.9.7 and later. For an older ggrepel call `srt.set_profile(ggrepel="0.9.6")`.

**Selecting cells and groups**

- `idents` filters the groups of the column in use. Seurat filters on the active identity even when `group.by` names another column.
- `cells` keeps the order the cells have in the object. Seurat keeps the order in which they were passed. This only shows in `do_heatmap`.

**Random jitter**

- From ggplot2 3.5 on, the jitter of violin points is drawn again every time a plot is printed. SeuratPlot gives the jitter of the first print after the plot was made, which is what a script that makes and saves a plot produces.

**Legends**

- ggplot2 orders two legends by a hash of their contents. SeuratPlot computes the same hash. The hash depends on the last bit of the numbers behind the plot, and R adds numbers with more digits on Intel and AMD processors than on Apple Silicon. SeuratPlot follows the processor it runs on. If your R figures were made on the other kind of machine, say so with `srt.set_profile(arch="x86_64")` or `srt.set_profile(arch="arm64")`. Otherwise the two legends of a dot plot can swap places.
- The arithmetic of Intel and AMD processors is reproduced exactly on any machine and was checked against R. The Apple Silicon setting follows from R's source and was not compared with an R install on such a machine.
- Dot plot averages go through `expm1` and `log1p` of the system's C library, as in R. Linux, macOS and Windows each have their own. In rare cases one of them rounds the last bit the other way, which again can swap two legends when R ran on another system.
- For the same reason the two legends of a heatmap can swap places when an object was scaled by Seurat 5 and you plot with the Seurat 6 profile, or the other way round. Passing the object's own scaled values with `layer=` avoids it.

**Heatmap**

- `do_heatmap` scales any gene you ask for. Seurat leaves out genes that are not in `scale.data`.
- `raster=False` is accepted with a warning. The heatmap is always drawn as an image.

**Arguments Seurat rejects**

- `dot_plot` accepts `dot_min` together with `scale_min`. Seurat stops with an error for that pair.
- `vln_plot(stack=True, split_plot=True)` without `flip=True` stops with an error, as it does in Seurat, where the half violins cannot be drawn lying down.
- `feature_scatter` accepts `split_by` under the Seurat 4 profile, where Seurat has no such argument.

**Output files**

- In a PDF the colour bar is stored as a small image. R stores 300 colour steps and lets the viewer blend them. The difference shows only at high zoom.
- Above 100,000 cells the points of a violin plot become one image, as in Seurat with the ggrastr package installed. Seurat without ggrastr keeps them as single shapes. `raster=False` does the same here.
- That image is drawn by another graphics library in R (Cairo) than the rest of the plot. SeuratPlot copies how it builds its circles. The edges of points can still differ by a shade.
- A few single letters sit one pixel away from where R puts them in a PNG.

**Fonts and platforms**

- The R references were rendered on Linux with Liberation Sans, which has the metrics of Helvetica and Arial. Other fonts follow the same rules but were not compared pixel by pixel.
- Letter shapes in a PNG come from FreeType on both sides. R uses the FreeType of the system and matplotlib carries its own copy. When the two versions differ, the edges of some letters differ by a shade. Where text sits and how wide it is does not depend on FreeType.
- matplotlib wheels from PyPI older than 3.11 carry FreeType 2.6, which cannot shape letters the way current versions do. That is the newest matplotlib PyPI has for Python 3.10. SeuratPlot comes close there and the tests pass, but letters are not pixel exact. PDF and SVG output is not affected, and conda-forge builds of matplotlib use a current FreeType.
- Windows was not tested.

**Drawing into your own Axes**

- With `ax=` the plot fills the Axes you give and puts its legend to the right of it. Leave room for the legend. The spacing rules of patchwork apply only when SeuratPlot makes the figure.

**Jupyter**

- The inline backend crops figures by default, which shifts the layout. See the [user guide](guide.md) for the setting that turns it off.

## Seurat slips that SeuratPlot copies

These look unintended in Seurat. SeuratPlot does the same so that figures match.

- With more than two colours, `FeaturePlot` in Seurat 5 and 6 sorts cells into two groups, whatever the number of colours. Seurat 4 uses as many groups as colours. A blended feature plot therefore shows each feature as off or on in Seurat 5 and 6.
- `DoHeatmap(draw.lines = FALSE)` leaves the last group out of the legend.
- `VlnPlot(split.plot = TRUE)` in Seurat 5.4 and later draws both halves of a violin on one side for every other group.
- `VlnPlot(stack = TRUE, cols = ...)` labels the legend with group names even when the colours stand for features.
- A feature that is zero in every cell is drawn in the middle colour of the scale by `FeaturePlot`, not the lowest.
- `DotPlot(split.by = ...)` in Seurat 4 picks the colour of a row from the active identity. Rows of another grouping come out grey.

## Not built

- `shape_by` and `label_size_cutoff` in `dim_plot`.
- `shape_by`, `coord_fixed`, `by_col=False`, `interactive` and a single palette name for `cols` in `feature_plot`.
- `blend=True` together with `split_by`.
- `shape_by`, `span`, `smooth`, `jitter` and `log` in `feature_scatter`.
- `stack=True` together with `sort` or `log` in `vln_plot`.
- `stack` and `fill_by` in `ridge_plot`.
- Plots outside this list of eight, such as `DimHeatmap`, `VizDimLoadings`, `SpatialPlot` and `CellScatter`.
