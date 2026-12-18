# Reference plots for the layout heavy tier: DoHeatmap, several panels in one
# call, split.by, stacked violins and blended feature plots.
# Usage: Rscript reference_hard.R <object.rds> <output_dir>

suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
source(file.path(script_dir, "dump_lib.R"))

obj <- readRDS(args[1])
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
# A call that this Seurat version does not support is reported and skipped.
d <- function(p, name, width = 7, height = 5) {
  tryCatch(dump_plot(p, name, out, width = width, height = height),
           error = function(e) message("skipped ", name, ": ", conditionMessage(e)))
}
v5 <- packageVersion("Seurat") >= "5.0.0"

wanted <- c("IL7R", "CCR7", "CD14", "LYZ", "S100A4", "MS4A1", "CD79A", "CD8A", "FCGR3A", "MS4A7", "GNLY", "NKG7", "FCER1A", "CST3", "PPBP")
scaled <- if (v5) rownames(GetAssayData(obj, layer = "scale.data")) else rownames(GetAssayData(obj, slot = "scale.data"))
genes <- wanted[wanted %in% scaled]
writeLines(genes, file.path(out, "heatmap_genes.txt"))

d(DoHeatmap(obj, features = genes), "doheatmap_default", 8, 5)
d(DoHeatmap(obj, features = genes, group.by = "cell_type"), "doheatmap_celltype", 9, 6)
d(DoHeatmap(obj, features = genes, label = FALSE), "doheatmap_nolabel", 8, 5)
d(DoHeatmap(obj, features = genes, group.bar = FALSE), "doheatmap_nobar", 8, 5)
d(DoHeatmap(obj, features = genes, draw.lines = FALSE, size = 4, angle = 90), "doheatmap_nolines", 8, 5)
d(DoHeatmap(obj, features = genes, slot = "data", disp.max = 4), "doheatmap_data", 8, 5)
d(DoHeatmap(obj, features = genes, disp.min = -1, disp.max = 1.5, group.colors = c("red", "blue", "green3"), lines.width = 30, group.bar.height = 0.05), "doheatmap_options", 8, 5)
d(DoHeatmap(obj, features = genes[1:6], cells = colnames(obj)[1:500]) + NoLegend(), "doheatmap_cells_nolegend", 6, 4)

d(VlnPlot(obj, c("MS4A1", "CD3E", "LYZ"), pt.size = 0), "vlnplot_multi3", 10, 4)
d(VlnPlot(obj, c("MS4A1", "CD3E", "LYZ", "NKG7"), pt.size = 0, ncol = 2), "vlnplot_multi4_ncol2", 8, 8)
d(VlnPlot(obj, c("nFeature_RNA", "nCount_RNA"), group.by = "cell_type"), "vlnplot_multi_meta", 9, 5)
d(RidgePlot(obj, c("MS4A1", "LYZ"), ncol = 2), "ridgeplot_multi2", 10, 4)
d(FeaturePlot(obj, c("MS4A1", "CD3E")), "featureplot_multi2", 10, 4.5)
d(FeaturePlot(obj, c("MS4A1", "CD3E", "LYZ", "NKG7")), "featureplot_multi4", 8, 7)
d(FeaturePlot(obj, c("MS4A1", "CD3E", "LYZ"), ncol = 3), "featureplot_multi3_ncol3", 12, 4)
d(FeaturePlot(obj, c("MS4A1", "CD3E", "LYZ", "NKG7", "PPBP", "CD8A", "FCGR3A")), "featureplot_multi7", 10, 9)
d(FeaturePlot(obj, c("MS4A1", "LYZ"), keep.scale = "all"), "featureplot_keepscale_all", 10, 4.5)
d(DimPlot(obj, group.by = c("seurat_clusters", "cell_type")), "dimplot_multi_group", 12, 4.5)
d(DimPlot(obj, group.by = c("seurat_clusters", "condition"), ncol = 1), "dimplot_multi_group_ncol1", 6, 8)

d(DimPlot(obj, split.by = "condition"), "dimplot_split", 9, 4.5)
d(DimPlot(obj, group.by = "cell_type", split.by = "condition", label = TRUE) + NoLegend(), "dimplot_split_label", 8, 4.5)
d(DimPlot(obj, split.by = "cell_type", ncol = 3), "dimplot_split_ncol3", 9, 8)
d(FeaturePlot(obj, "MS4A1", split.by = "condition"), "featureplot_split", 9, 4.5)
d(FeaturePlot(obj, c("MS4A1", "LYZ"), split.by = "condition"), "featureplot_split2", 9, 8)
d(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA", split.by = "condition"), "featurescatter_split", 9, 4.5)

d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1", "NKG7", "PPBP"), stack = TRUE), "vlnplot_stack", 8, 5)
d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1", "NKG7", "PPBP"), stack = TRUE, flip = TRUE), "vlnplot_stack_flip", 6, 7)
d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1"), stack = TRUE, flip = TRUE, fill.by = "ident", group.by = "cell_type") + NoLegend(), "vlnplot_stack_flip_ident", 6, 6)
d(RidgePlot(obj, c("IL7R", "LYZ", "MS4A1", "NKG7"), stack = TRUE), "ridgeplot_stack", 8, 5)

d(FeaturePlot(obj, c("MS4A1", "CD79A"), blend = TRUE), "featureplot_blend", 14, 4)
d(FeaturePlot(obj, c("LYZ", "CD14"), blend = TRUE, blend.threshold = 0.3, cols = c("lightgrey", "darkgreen", "purple")), "featureplot_blend_options", 14, 4)

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done\n")

# More combinations of the options above.
d(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA", group.by = c("seurat_clusters", "cell_type")), "featurescatter_multi_group", 12, 4.5)
d(DimPlot(obj, group.by = c("seurat_clusters", "cell_type"), split.by = "condition"), "dimplot_multi_group_split", 9, 8)
d(FeaturePlot(obj, c("MS4A1", "LYZ", "NKG7"), split.by = "condition", label = TRUE, max.cutoff = "q90", order = TRUE), "featureplot_split_label_cutoff", 8, 10)
d(FeaturePlot(obj, c("MS4A1", "LYZ"), min.cutoff = c("q10", 1), max.cutoff = c(3, "q95"), cols = c("grey90", "red3")), "featureplot_multi_cutoffs", 10, 4.5)
d(FeaturePlot(obj, c("MS4A1", "LYZ"), split.by = "condition", keep.scale = NULL), "featureplot_split_keepscale_null", 9, 8)
d(FeaturePlot(obj, c("MS4A1", "LYZ"), split.by = "condition", keep.scale = "all"), "featureplot_split_keepscale_all", 9, 8)
d(FeaturePlot(obj, c("NKG7", "GNLY"), blend = TRUE, order = TRUE, label = TRUE, pt.size = 1), "featureplot_blend_order_label", 14, 4)
d(DoHeatmap(obj, features = genes[1:8], group.by = c("seurat_clusters", "condition")), "doheatmap_multi_group", 12, 4)
d(VlnPlot(obj, c("MS4A1", "LYZ"), split.by = "condition", pt.size = 0), "vlnplot_multi_split", 10, 4)

# Stacked violins with more options.
d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1"), stack = TRUE, same.y.lims = TRUE), "vlnplot_stack_samey", 6, 4)
d(VlnPlot(obj, c("nFeature_RNA", "nCount_RNA", "LYZ"), stack = TRUE, flip = TRUE, adjust = 2, group.by = "cell_type"), "vlnplot_stack_flip_meta", 6, 6)
d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1", "NKG7"), stack = TRUE, fill.by = "ident", idents = c("0", "1", "4", "6")), "vlnplot_stack_idents", 6, 4)
d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1"), stack = TRUE, flip = TRUE, fill.by = "ident", cols = c("red", "blue", "green3", "orange", "purple", "brown", "pink", "grey40", "cyan3")), "vlnplot_stack_flip_cols", 6, 5)
d(VlnPlot(obj, c("IL7R", "LYZ", "MS4A1"), stack = TRUE, cols = c("red", "blue", "green3")), "vlnplot_stack_cols_feature", 6, 4)
d(VlnPlot(obj, c("IL7R", "LYZ"), stack = TRUE, flip = TRUE, add.noise = FALSE), "vlnplot_stack_flip_nonoise", 5, 4)

# Stacked violins split by a second variable.
sf <- c("IL7R", "LYZ", "MS4A1")
d(VlnPlot(obj, sf, stack = TRUE, group.by = "cell_type", split.by = "condition"), "vlnplot_stacksplit", 8, 5)
d(VlnPlot(obj, sf, stack = TRUE, flip = TRUE, group.by = "cell_type", split.by = "condition"), "vlnplot_stacksplit_flip", 7, 6)
d(VlnPlot(obj, sf, stack = TRUE, group.by = "cell_type", split.by = "condition", split.plot = TRUE), "vlnplot_stacksplit_half", 8, 5)
d(VlnPlot(obj, sf, stack = TRUE, flip = TRUE, group.by = "cell_type", split.by = "condition", split.plot = TRUE), "vlnplot_stacksplit_half_flip", 7, 6)
d(VlnPlot(obj, sf, stack = TRUE, flip = TRUE, split.by = "condition", cols = c("orange", "steelblue")), "vlnplot_stacksplit_cols", 7, 6)
d(VlnPlot(obj, c("LYZ", "NKG7"), stack = TRUE, split.by = "condition", idents = c("0", "1", "4"), cols = "interaction"), "vlnplot_stacksplit_interaction", 7, 4)
d(VlnPlot(obj, sf, stack = TRUE, flip = TRUE, split.by = "condition", same.y.lims = TRUE) + NoLegend(), "vlnplot_stacksplit_samey", 6, 5)

# Violin points drawn as an image. Seurat does this above 100,000 cells when ggrastr is installed.
d(VlnPlot(obj, "LYZ", raster = TRUE), "vlnplot_raster", 7, 5)
d(VlnPlot(obj, "LYZ", group.by = "cell_type", split.by = "condition", raster = TRUE), "vlnplot_raster_split", 7, 5)
d(VlnPlot(obj, "MS4A1", pt.size = 2, raster = TRUE, raster.dpi = 300), "vlnplot_raster_dpi", 6, 4)
d(VlnPlot(obj, c("LYZ", "MS4A1"), raster = TRUE), "vlnplot_raster_multi", 9, 4)

# Labels moved apart by ggrepel. ggrepel takes a seed from R's random stream when the plot
# is drawn, so the stream is set right before each plot.
rp <- function(expr, name, w, h) {
  set.seed(42)
  d(expr, name, w, h)
}
rp(DimPlot(obj, label = TRUE, repel = TRUE), "dimplot_repel", 7, 5)
rp(DimPlot(obj, group.by = "cell_type", label = TRUE, repel = TRUE) + NoLegend(), "dimplot_repel_celltype", 6, 5)
rp(DimPlot(obj, group.by = "cell_type", label = TRUE, repel = TRUE, label.box = TRUE) + NoLegend(), "dimplot_repel_box", 6, 5)
rp(DimPlot(obj, group.by = "cell_type", label = TRUE, repel = TRUE, label.size = 6, label.color = "navy"), "dimplot_repel_size", 8, 5)
rp(FeaturePlot(obj, "LYZ", label = TRUE, repel = TRUE), "featureplot_repel", 7, 5)
rp(DimPlot(obj, reduction = "pca", group.by = "cell_type", label = TRUE, repel = TRUE, pt.size = 0.2) + NoLegend(), "dimplot_repel_pca", 5, 4)
rp(DimPlot(obj, reduction = "pca", group.by = "cell_type", label = TRUE, repel = TRUE, label.size = 7) + NoLegend(), "dimplot_repel_crowded", 5, 4)
rp(DimPlot(obj, reduction = "pca", group.by = "cell_type", label = TRUE, repel = TRUE, label.box = TRUE, label.size = 5) + NoLegend(), "dimplot_repel_box_crowded", 5, 4)
rp(DimPlot(obj, split.by = "condition", label = TRUE, repel = TRUE), "dimplot_repel_split", 9, 4)
rp(DimPlot(obj, group.by = c("seurat_clusters", "cell_type"), label = TRUE, repel = TRUE), "dimplot_repel_multi", 11, 4.5)
rp(DimPlot(obj, label = TRUE, repel = TRUE, shuffle = TRUE, seed = 7), "dimplot_repel_shuffle", 7, 5)
rp(FeaturePlot(obj, c("LYZ", "MS4A1"), label = TRUE, repel = TRUE), "featureplot_repel_multi", 9, 4)
