# SeuratPlot
# Copyright (C) 2026 Taeyun Kim
# SPDX-License-Identifier: GPL-3.0-or-later

"""SeuratPlot draws Seurat's plots from an AnnData object.

Each function mirrors one Seurat plotting function and aims to produce a
figure that cannot be told apart from R's output for the same data.
"""

from ._color import hue_pal
from ._dimplot import dim_plot
from ._dotplot import dot_plot
from ._exiplot import ridge_plot, vln_plot
from ._featureplot import elbow_plot, feature_plot, feature_scatter
from ._fonts import get_font, set_font
from ._ggplot import no_legend, plot_data, rotated_axis
from ._heatmap import do_heatmap
from ._profile import Profile, get_profile, set_profile
from ._rtext import set_text_rendering

__version__ = "0.1.0"

DimPlot = dim_plot
FeaturePlot = feature_plot
FeatureScatter = feature_scatter
ElbowPlot = elbow_plot
NoLegend = no_legend
DotPlot = dot_plot
RotatedAxis = rotated_axis
VlnPlot = vln_plot
RidgePlot = ridge_plot
DoHeatmap = do_heatmap

__all__ = [
    "DimPlot",
    "DoHeatmap",
    "DotPlot",
    "ElbowPlot",
    "FeaturePlot",
    "FeatureScatter",
    "NoLegend",
    "Profile",
    "RidgePlot",
    "RotatedAxis",
    "VlnPlot",
    "dim_plot",
    "do_heatmap",
    "dot_plot",
    "elbow_plot",
    "feature_plot",
    "feature_scatter",
    "get_font",
    "get_profile",
    "hue_pal",
    "no_legend",
    "plot_data",
    "ridge_plot",
    "rotated_axis",
    "set_font",
    "set_profile",
    "set_text_rendering",
    "vln_plot",
]
