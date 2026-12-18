# How SeuratPlot works

A Seurat plot is a ggplot2 object with the cowplot theme, often wrapped by patchwork, and drawn by one of R's graphics devices. SeuratPlot rebuilds each of those steps on top of matplotlib. This page explains the parts and why they exist.

## The idea

matplotlib and ggplot2 disagree on almost every default. Changing an rc file gets the colours and the font right, but not the layout. In ggplot2 the plotting area is whatever is left after titles, axis text and legends have taken their room. In matplotlib the plotting area comes first.

SeuratPlot therefore does not style a matplotlib plot. It computes the layout ggplot2 would compute, in ggplot2's own units, and then places every element on a matplotlib figure at that position. matplotlib is used as a drawing surface and as the object you get back.

## Layers

1. **Data.** `_data.py` reads an AnnData object the way Seurat reads its own. It finds features in `var_names`, `raw` or `obs`, picks the grouping, and orders groups the way R orders factor levels.
2. **Seurat logic.** One module per plot holds what the Seurat function does before it calls ggplot2. Examples are the average and percent expressed of a dot plot, the noise added to violin plots, cell order, cutoffs, and the split of a feature plot into bins.
3. **R numerics.** `_rmath.py`, `_rrandom.py`, `_breaks.py` and `_color.py` reproduce base R, scales and colorspace. This covers `mean` and `sum` in extended precision, `density`, `cut`, `hclust`, the random number generator, axis breaks and colour ramps.
4. **Plot layout.** `_ggplot.py` lays out a single plot the way ggplot2 and cowplot do. `_guides.py` builds legends and colour bars. `_patchwork.py` arranges several plots with patchwork's rules.
5. **Device.** `_fonts.py`, `_rtext.py`, `_rshape.py`, `_rimage.py` and `_painter.py` draw text, points and images the way R's devices do.
6. **Versions.** `_profile.py` holds every rule that changed between versions of Seurat, ggplot2, R or rlang.

## Details that matter more than they seem

**Units.** grid counts 72.27 points to the inch and matplotlib counts 72. Every size from a ggplot2 theme is converted. A line width of 0.5 in ggplot2 is 0.5 mm scaled by 72.27 / 25.4, not half a point.

**Text size decides the layout.** The width of the axis text decides where the plotting area starts. SeuratPlot measures text the way each R device does. svglite uses the font's own metrics, ragg uses pixel aligned metrics, and `pdf()` uses Adobe's metrics for Helvetica whatever fonts are installed. The measuring mode follows the output format.

**Legend order is a hash.** When a plot has two legends, ggplot2 orders them by a hash of their contents. SeuratPlot implements that hash, which is XXH3 over R's serialisation of the guide. The hash depends on the last bit of the colour scale's limits, so the numbers behind a dot plot or a heatmap have to match R bit for bit. That is why R's arithmetic is ported and not approximated. R adds in 80 bit extended precision on Intel and AMD processors. Where the machine has no such type, as on Windows and Apple Silicon, SeuratPlot carries out the same additions with whole numbers.

**Raster text.** ragg places each glyph on a whole pixel, renders it at a whole pixel size and applies a gamma of 1.6. Turned text is filled from glyph outlines without that gamma. `_rtext.py` does both. Glyph bitmaps come straight from FreeType, so the result does not depend on the matplotlib version.

**PDF text.** R's `pdf()` writes Helvetica as a core font that is not embedded, with its own kerning. SeuratPlot writes the same, which keeps text editable in Illustrator and Inkscape.

**Points.** A ggplot2 point of size 1 has a diameter that depends on the device resolution and the stroke. `_rshape.py` and `_scatter.py` reproduce the size, the antialiasing of ragg and the raster mode Seurat switches to above 100,000 cells.

**Images.** A heatmap is drawn cell by cell with the nearest pixel rule ragg uses. In a PDF or SVG the image is stored at its own resolution.

**Repelled labels.** `repel=True` runs ggrepel's simulation. `_repel.py` follows its arithmetic step by step and starts from the same random numbers, which come from R's random stream at the moment the plot is printed.

**Rasterised points.** Above 100,000 cells Seurat lets ggrastr draw violin points on an off-screen Cairo device and puts the result back as one image. `_rlayer.py` builds that image at the size of the panel, with circles made of the same straight pieces Cairo uses, and `_rimage.py` scales it onto the page with the smoothing of ragg.

**Version profiles.** `srt.set_profile(seurat=..., ggplot2=..., r=..., rlang=..., arch=...)` selects the behaviour of a given setup. Each rule is a named property on `Profile` with the version where it changed, for example `violin_fill_first` for Seurat 5.4.0.

## What a plot function returns

A matplotlib `Figure`, or a list of figures with `combine=False`. The figure carries a locator that recomputes the layout when the figure is resized or saved to another format, so the same object gives the ragg look as PNG and the `pdf()` look as PDF. `srt.plot_data(fig)` returns the numbers behind the plot.

Passing `ax=` draws into an existing Axes. The plot then fills that Axes and patchwork's spacing does not apply.

## How it is checked

Every plot is drawn in R with real Seurat and compared with SeuratPlot at four levels.

1. The numbers behind the plot.
2. Text, points and outlines against R's SVG.
3. The plotting area against R's layout table for the PNG and the PDF device.
4. The PNG against R's PNG, pixel by pixel.

The scripts are in `validation/` and the results in [parity_report.md](parity_report.md). The test suite runs a small version of the same comparison from files stored in `tests/data/`, for five R setups.

## Adding a plot or an option

Read the Seurat and ggplot2 source first. Add the R call to `validation/r/`, render the reference with real R, and work until the comparison is clean. A rule that comes from the source is better than one fitted to a picture. Details are in [CONTRIBUTING.md](../CONTRIBUTING.md).
