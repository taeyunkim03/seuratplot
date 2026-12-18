# Reference plots for the scatter and line tier.
# Usage: Rscript reference_easy.R <object.rds> <output_dir>

suppressMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
source(file.path(script_dir, "dump_lib.R"))

obj <- readRDS(args[1])
out <- args[2]

hl <- colnames(obj)[obj$cell_type == "B cells"]

dump_plot(DimPlot(obj), "dimplot_default", out)
dump_plot(DimPlot(obj, label = TRUE), "dimplot_label", out)
dump_plot(DimPlot(obj, group.by = "cell_type"), "dimplot_celltype", out)
dump_plot(DimPlot(obj, group.by = "cell_type", label = TRUE) + NoLegend(), "dimplot_celltype_label_nolegend", out, width = 5, height = 5)
dump_plot(DimPlot(obj, reduction = "pca"), "dimplot_pca", out)
dump_plot(DimPlot(obj, reduction = "tsne"), "dimplot_tsne", out)
dump_plot(DimPlot(obj, cells.highlight = hl), "dimplot_highlight", out)
dump_plot(DimPlot(obj, group.by = "condition", cols = c("grey70", "#D55E00")), "dimplot_cols", out)
dump_plot(DimPlot(obj, pt.size = 2), "dimplot_ptsize2", out)
dump_plot(DimPlot(obj, group.by = "cell_type"), "dimplot_wide", out, width = 10, height = 4)
dump_plot(DimPlot(obj), "dimplot_small", out, width = 4, height = 3.5)
dump_plot(DimPlot(obj, label = TRUE, label.box = TRUE), "dimplot_labelbox", out)
dump_plot(DimPlot(obj, order = c("3", "1")), "dimplot_order", out)

dump_plot(FeaturePlot(obj, "MS4A1"), "featureplot_ms4a1", out)
dump_plot(FeaturePlot(obj, "LYZ", order = TRUE), "featureplot_lyz_order", out)
dump_plot(FeaturePlot(obj, "CD3E", min.cutoff = "q10", max.cutoff = "q90"), "featureplot_cutoff", out)
dump_plot(FeaturePlot(obj, "nCount_RNA"), "featureplot_ncount", out)
dump_plot(FeaturePlot(obj, "NKG7", cols = c("grey90", "red3"), pt.size = 1), "featureplot_cols", out, width = 5, height = 5)
dump_plot(FeaturePlot(obj, "CD8A", label = TRUE), "featureplot_label", out)

dump_plot(FeatureScatter(obj, "MS4A1", "CD79A"), "featurescatter_genes", out)
dump_plot(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA"), "featurescatter_meta", out)
dump_plot(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA", group.by = "cell_type"), "featurescatter_celltype", out)

dump_plot(ElbowPlot(obj), "elbowplot_default", out)
dump_plot(ElbowPlot(obj, ndims = 50), "elbowplot_50", out, width = 6, height = 4)

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done\n")
