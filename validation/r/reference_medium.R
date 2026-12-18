# Reference plots for the summary tier: DotPlot, VlnPlot and RidgePlot.
# Usage: Rscript reference_medium.R <object.rds> <output_dir>

suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
source(file.path(script_dir, "dump_lib.R"))

obj <- readRDS(args[1])
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

markers <- c("IL7R", "CCR7", "CD14", "LYZ", "MS4A1", "CD8A", "FCGR3A", "NKG7", "PPBP")
grouped <- list(T = c("IL7R", "CCR7", "CD8A"), Myeloid = c("CD14", "LYZ", "FCGR3A"), B = c("MS4A1", "CD79A"))

dump_dot <- function(p, name, ...) {
  d <- p$data
  for (col in c("avg.exp", "pct.exp", "avg.exp.scaled")) {
    if (is.numeric(d[[col]])) d[[paste0(col, ".hex")]] <- sprintf("%a", d[[col]])
  }
  write.csv(d, file.path(out, paste0(name, "_data.csv")), row.names = FALSE)
  dump_plot(p, name, out, ...)
}

dump_dot(DotPlot(obj, features = markers), "dotplot_default", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, group.by = "cell_type") + RotatedAxis(), "dotplot_celltype_rotated", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, cols = c("lightgrey", "red"), dot.scale = 8), "dotplot_cols", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, scale = FALSE), "dotplot_noscale", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, col.min = -1, col.max = 1, scale.min = 0, scale.max = 100), "dotplot_limits", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, dot.min = 0.1), "dotplot_dotmin", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, cluster.idents = TRUE), "dotplot_cluster", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, cols = "RdBu"), "dotplot_brewer", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, scale.by = "size"), "dotplot_scaleby_size", width = 8, height = 5)
dump_dot(DotPlot(obj, features = markers, idents = c("0", "1", "2", "3")), "dotplot_idents", width = 7, height = 4)
dump_dot(DotPlot(obj, features = markers, group.by = "cell_type", split.by = "condition", cols = c("blue", "red")), "dotplot_split", width = 8, height = 6)
dump_dot(DotPlot(obj, features = grouped, group.by = "cell_type"), "dotplot_grouped", width = 9, height = 5)
dump_dot(DotPlot(obj, features = markers[1:3]), "dotplot_few", width = 5, height = 5)

dump_vln <- function(p, name, ...) {
  dump_plot(p, name, out, ...)
}
dump_vln(VlnPlot(obj, "MS4A1"), "vlnplot_default")
dump_vln(VlnPlot(obj, "LYZ", pt.size = 0), "vlnplot_nopts")
dump_vln(VlnPlot(obj, "LYZ", group.by = "cell_type"), "vlnplot_celltype")
dump_vln(VlnPlot(obj, "nCount_RNA", pt.size = 0.5), "vlnplot_meta")
dump_vln(VlnPlot(obj, "nFeature_RNA", log = TRUE, pt.size = 0), "vlnplot_log")
dump_vln(VlnPlot(obj, "NKG7", cols = c("grey70", "#D55E00"), group.by = "condition", pt.size = 1), "vlnplot_cols", width = 4, height = 5)
dump_vln(VlnPlot(obj, "CD3E", y.max = 6, adjust = 2, pt.size = 0), "vlnplot_ymax_adjust")
dump_vln(VlnPlot(obj, "LYZ", sort = TRUE, pt.size = 0), "vlnplot_sort")
if (packageVersion("Seurat") >= "5.0.0") {
  dump_vln(VlnPlot(obj, "LYZ", idents = c("0", "1", "2"), pt.size = 0.2, alpha = 0.5), "vlnplot_idents", width = 5, height = 4)
} else {
  dump_vln(VlnPlot(obj, "LYZ", idents = c("0", "1", "2"), pt.size = 0.2), "vlnplot_idents", width = 5, height = 4)
}
dump_vln(VlnPlot(obj, "LYZ", pt.size = 0) + NoLegend(), "vlnplot_nolegend", width = 6, height = 4)
dump_vln(VlnPlot(obj, "LYZ", group.by = "cell_type", split.by = "condition", pt.size = 0), "vlnplot_split")
dump_vln(VlnPlot(obj, "LYZ", group.by = "cell_type", split.by = "condition", split.plot = TRUE, pt.size = 0), "vlnplot_splitplot")
dump_vln(VlnPlot(obj, "LYZ", group.by = "cell_type", split.by = "condition"), "vlnplot_split_pts")
dump_vln(VlnPlot(obj, c("MS4A1", "CD3E", "LYZ"), pt.size = 0), "vlnplot_multi", width = 10, height = 4)
dump_vln(VlnPlot(obj, markers[1:5], stack = TRUE), "vlnplot_stack", width = 8, height = 5)
dump_vln(VlnPlot(obj, markers[1:5], stack = TRUE, flip = TRUE), "vlnplot_stack_flip", width = 6, height = 7)

dump_plot(RidgePlot(obj, "LYZ"), "ridgeplot_default", out)
dump_plot(RidgePlot(obj, "MS4A1", group.by = "cell_type"), "ridgeplot_celltype", out)
dump_plot(RidgePlot(obj, "nFeature_RNA", cols = hcl.colors(9, "Viridis")), "ridgeplot_meta_cols", out)
dump_plot(RidgePlot(obj, "NKG7", sort = TRUE, y.max = 5), "ridgeplot_sort_ymax", out)
dump_plot(RidgePlot(obj, "nCount_RNA", log = TRUE), "ridgeplot_log", out)
dump_plot(RidgePlot(obj, "CD3E", idents = c("0", "1", "2")) + NoLegend(), "ridgeplot_idents_nolegend", out, width = 5, height = 4)
dump_plot(RidgePlot(obj, c("MS4A1", "LYZ"), ncol = 2), "ridgeplot_multi", out, width = 10, height = 4)
dump_plot(RidgePlot(obj, markers[1:4], stack = TRUE), "ridgeplot_stack", out, width = 8, height = 5)

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done\n")
