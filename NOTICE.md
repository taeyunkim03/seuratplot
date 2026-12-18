# Notice

SeuratPlot
Copyright (C) 2026 Taeyun Kim

This program is free software. You can redistribute it and modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License or, at your option, any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY, without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the file `LICENSE` for the full text.

## Where the behaviour comes from

SeuratPlot is written in Python and reproduces the behaviour of the R software below. Parts of it are ports of their algorithms and default values. It is licensed under the GPL because some of these sources are.

| Source | License | What SeuratPlot takes from it |
| --- | --- | --- |
| R (base, stats, grid, grDevices) | GPL-2 or GPL-3 | Arithmetic of `mean` and `sum`, `density`, `cut`, `hclust`, `quantile`, the random number generator, colour names, units, the behaviour of the `pdf()` device |
| Seurat and SeuratObject | MIT | The logic and defaults of every plot |
| ggplot2 and gtable | MIT | Layout, scales, legends and colour bars |
| scales and farver | MIT | Axis breaks, number labels, palettes, colour ramps and colour space conversions |
| patchwork | MIT | The arrangement of several plots |
| rlang | MIT | The hash that orders legends, which is XXH3 by Yann Collet (BSD 2-Clause) |
| cowplot | GPL-2 | Theme values |
| ggridges | GPL-2 | Theme values and the scaling of ridge lines |
| ragg | MIT | How text, points and images are drawn in a PNG |
| svglite | GPL-2 or later | How text is measured in an SVG |
| ggrepel | GPL-3 | The placement of labels with `repel=True` |
| Cairo (R package) | GPL-2 or GPL-3 | How the points of a rasterised layer are drawn |
| cairo graphics library | LGPL-2.1 or MPL-1.1 | How a circle is turned into straight pieces |
| ggrastr | MIT | The size and resolution of a rasterised layer |
| scattermore | GPL-3 or later | How points are binned into an image in the raster mode above 100,000 cells |

SeuratPlot is an independent project. It is not affiliated with or endorsed by the authors of any of these packages.

The files in `tests/data/` were made by running Seurat on the `pbmc_small` dataset that ships with SeuratObject.
