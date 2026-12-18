# Small reference set used by the test suite. It is built from the pbmc_small
# object that ships with SeuratObject, so the stored files stay tiny.
# Usage: Rscript reference_small.R <output_dir>

suppressMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
source(file.path(script_dir, "dump_lib.R"))
out <- args[1]
dir.create(file.path(out, "object"), showWarnings = FALSE, recursive = TRUE)

data("pbmc_small")
obj <- suppressWarnings(UpdateSeuratObject(pbmc_small))
obj <- suppressWarnings(suppressMessages(RunUMAP(obj, dims = 1:10, n.neighbors = 15, verbose = FALSE, seed.use = 42)))
obj$cluster <- Idents(obj)
obj$stage <- factor(c("early", "mid", "late")[(seq_len(ncol(obj)) %% 3) + 1], levels = c("early", "mid", "late"))
obj$batch <- factor(c("a", "b")[(seq_len(ncol(obj)) %% 2) + 1], levels = c("a", "b"))

# Scale every gene so the heatmap tests can compare the scaling with Seurat's.
obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)

get_layer <- function(object, name) {
  if (packageVersion("SeuratObject") >= "5.0.0") GetAssayData(object, layer = name) else GetAssayData(object, slot = name)
}
obj_dir <- file.path(out, "object")
# Seventeen significant digits keep every value exactly, so the tests can compare bit for bit.
exact <- function(m) {
  m <- as.matrix(m)
  matrix(sprintf("%.17g", m), nrow = nrow(m), dimnames = dimnames(m))
}
write.csv(exact(get_layer(obj, "data")), gzfile(file.path(obj_dir, "data.csv.gz")), quote = FALSE)
write.csv(exact(get_layer(obj, "scale.data")), gzfile(file.path(obj_dir, "scale_data.csv.gz")), quote = FALSE)
meta <- obj[[]]
write.csv(meta, file.path(obj_dir, "meta.csv"))
jsonlite::write_json(lapply(meta[sapply(meta, is.factor)], levels), file.path(obj_dir, "levels.json"))
for (r in c("pca", "tsne", "umap")) write.csv(Embeddings(obj, r), file.path(obj_dir, paste0("emb_", r, ".csv")))
write.csv(data.frame(stdev = Stdev(obj, "pca")), file.path(obj_dir, "pca_stdev.csv"), row.names = FALSE)

Idents(obj) <- "cluster"
hl <- colnames(obj)[obj$cluster == "1"]
w <- 5
h <- 4
dump_plot(DimPlot(obj), "dimplot_default", out, w, h)
dump_plot(DimPlot(obj, reduction = "tsne", group.by = "stage", label = TRUE), "dimplot_group_label", out, w, h)
dump_plot(DimPlot(obj, reduction = "pca", label = TRUE, label.box = TRUE) + NoLegend(), "dimplot_labelbox", out, 4, 4)
dump_plot(DimPlot(obj, cells.highlight = hl, pt.size = 0.5), "dimplot_highlight", out, w, h)
dump_plot(DimPlot(obj, order = c("2"), cols = c("grey80", "orange", "purple")), "dimplot_order_cols", out, w, h)
dump_plot(DimPlot(obj, shuffle = TRUE, seed = 3), "dimplot_shuffle", out, w, h)
if (packageVersion("Seurat") >= "5.0.0") {
  dump_plot(DimPlot(obj, alpha = 0.6, pt.size = 2), "dimplot_alpha", out, w, h)
}
dump_plot(FeaturePlot(obj, "MS4A1"), "featureplot_default", out, w, h)
dump_plot(FeaturePlot(obj, "LYZ", order = TRUE, min.cutoff = "q10", max.cutoff = 5, reduction = "tsne"), "featureplot_cutoff", out, w, h)
dump_plot(FeaturePlot(obj, "nCount_RNA", cols = c("grey90", "darkgreen"), label = TRUE), "featureplot_meta", out, w, h)
dump_plot(FeatureScatter(obj, "MS4A1", "CD79A"), "featurescatter_default", out, w, h)
dump_plot(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA", group.by = "stage", pt.size = 2), "featurescatter_group", out, w, h)
dump_plot(ElbowPlot(obj), "elbowplot_default", out, w, h)
dump_plot(ElbowPlot(obj, ndims = 10), "elbowplot_10", out, 4, 3)

# Summary plots. The numbers behind them are stored exactly so the calculations can be tested.
genes <- c("MS4A1", "CD79A", "LYZ", "CST3", "NKG7", "PPBP")
dump_dot <- function(p, name, ...) {
  d <- p$data
  for (col in c("avg.exp", "pct.exp", "avg.exp.scaled")) d[[paste0(col, ".hex")]] <- sprintf("%a", d[[col]])
  write.csv(d[, setdiff(names(d), c("avg.exp", "pct.exp", "avg.exp.scaled"))], file.path(out, paste0(name, "_calc.csv")), row.names = FALSE)
  dump_plot(p, name, out, ...)
}
dump_curves <- function(p, name, ...) {
  dump_plot(p, name, out, ...)
  layer <- read.csv(file.path(out, paste0(name, "_layer1.csv")))
  if ("quantile" %in% names(layer)) layer <- layer[is.na(layer$quantile), ]
  keep <- intersect(c("group", "x", "y", "violinwidth", "density", "ymax"), names(layer))
  curves <- layer[, keep]
  for (col in setdiff(keep, "group")) curves[[col]] <- sprintf("%.15g", curves[[col]])
  write.csv(curves, gzfile(file.path(out, paste0(name, "_calc.csv.gz"))), row.names = FALSE, quote = FALSE)
  points <- file.path(out, paste0(name, "_layer2.csv"))
  if (file.exists(points)) {
    pts <- read.csv(points)
    write.csv(data.frame(x = sprintf("%.15g", pts$x)), file.path(out, paste0(name, "_jitter.csv")), row.names = FALSE, quote = FALSE)
  }
}
suppressWarnings({
  dump_dot(DotPlot(obj, features = genes), "dotplot_default", 6, 3.5)
  dump_dot(DotPlot(obj, features = genes, group.by = "stage", cols = c("grey90", "firebrick"), dot.scale = 8) + RotatedAxis(), "dotplot_rotated", 6, 3.5)
  dump_dot(DotPlot(obj, features = genes, cluster.idents = TRUE, scale = FALSE, dot.min = 0.2), "dotplot_cluster_noscale", 6, 3.5)
  dump_dot(DotPlot(obj, features = genes, split.by = "batch", cols = c("blue", "red")), "dotplot_split", 6, 4)
  dump_dot(DotPlot(obj, features = list(B = c("MS4A1", "CD79A"), Myeloid = c("LYZ", "CST3"), Other = "NKG7"), cols = "RdBu"), "dotplot_grouped", 7, 3.5)
})
dump_curves(VlnPlot(obj, "LYZ"), "vlnplot_default", w, h)
dump_curves(VlnPlot(obj, "nCount_RNA", group.by = "stage", pt.size = 0, sort = TRUE, cols = c("gold", "tomato", "steelblue")), "vlnplot_meta_sort", w, h)
dump_curves(VlnPlot(obj, "nFeature_RNA", log = TRUE, adjust = 0.5) + NoLegend(), "vlnplot_log", 4, 4)
dump_curves(suppressMessages(VlnPlot(obj, "LYZ", split.by = "batch")), "vlnplot_split", w, h)
dump_curves(suppressMessages(VlnPlot(obj, "CST3", split.by = "batch", split.plot = TRUE, pt.size = 0)), "vlnplot_splitplot", w, h)
dump_curves(suppressMessages(RidgePlot(obj, "LYZ")), "ridgeplot_default", w, h)
dump_curves(suppressMessages(RidgePlot(obj, "nCount_RNA", group.by = "stage", log = TRUE, sort = TRUE)), "ridgeplot_log", w, h)

# Layouts with several panels, the heatmap and the blended feature plot.
hm <- c("MS4A1", "CD79A", "LYZ", "CST3", "NKG7", "PPBP", "S100A8", "GNLY")
suppressWarnings(suppressMessages({
  dump_plot(DoHeatmap(obj, features = hm), "doheatmap_default", out, 6, 4)
  dump_plot(DoHeatmap(obj, features = hm, group.by = "stage", group.colors = c("gold", "tomato", "steelblue"), size = 4, angle = 0,
                      hjust = 0.5, disp.min = -1.5, disp.max = 2, lines.width = 2), "doheatmap_options", out, 6, 4)
  dump_plot(DoHeatmap(obj, features = hm[1:5], slot = "data", group.bar = FALSE), "doheatmap_data_nobar", out, 5, 3)
  dump_plot(FeaturePlot(obj, c("MS4A1", "LYZ", "CST3")), "featureplot_multi", out, 7, 6)
  dump_plot(FeaturePlot(obj, c("MS4A1", "LYZ"), split.by = "batch"), "featureplot_split", out, 6, 5.5)
  dump_plot(FeaturePlot(obj, c("MS4A1", "LYZ"), blend = TRUE), "featureplot_blend", out, 12, 3.5)
  dump_plot(DimPlot(obj, split.by = "batch", label = TRUE), "dimplot_split", out, 7, 4)
  dump_plot(DimPlot(obj, group.by = c("cluster", "stage")), "dimplot_multi_group", out, 9, 4)
  if (packageVersion("Seurat") >= "5.0.0") {
    dump_plot(FeatureScatter(obj, "MS4A1", "CD79A", split.by = "batch"), "featurescatter_split", out, 7, 4)
  }
  dump_plot(VlnPlot(obj, c("LYZ", "CST3", "MS4A1"), pt.size = 0), "vlnplot_multi", out, 8, 3.5)
  dump_plot(RidgePlot(obj, c("LYZ", "CST3"), ncol = 2), "ridgeplot_multi", out, 8, 3.5)
  dump_plot(VlnPlot(obj, c("LYZ", "CST3", "MS4A1", "NKG7"), stack = TRUE), "vlnplot_stack", out, 6, 3.5)
  dump_plot(VlnPlot(obj, c("LYZ", "CST3", "MS4A1"), stack = TRUE, flip = TRUE, fill.by = "ident", group.by = "stage"),
            "vlnplot_stack_flip", out, 4.5, 5)
  dump_plot(suppressMessages(VlnPlot(obj, c("LYZ", "CST3"), stack = TRUE, flip = TRUE, split.by = "batch")),
            "vlnplot_stack_split", out, 5, 4)
  dump_plot(VlnPlot(obj, "LYZ", raster = TRUE), "vlnplot_raster", out, 5, 4)
  # ggrepel takes its seed from R's random stream when the plot is drawn.
  set.seed(42)
  dump_plot(DimPlot(obj, label = TRUE, repel = TRUE), "dimplot_repel", out, 5, 4)
}))

info <- list(
  rlang = as.character(packageVersion("rlang")), ggridges = as.character(packageVersion("ggridges")),
  ggrepel = as.character(packageVersion("ggrepel")),
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  seurat = as.character(packageVersion("Seurat")), seuratobject = as.character(packageVersion("SeuratObject")),
  ggplot2 = as.character(packageVersion("ggplot2")), cowplot = as.character(packageVersion("cowplot")),
  scales = as.character(packageVersion("scales")), patchwork = as.character(packageVersion("patchwork")),
  r = R.version.string, device = "ragg::agg_png, svglite and pdf", font = systemfonts::match_fonts("sans")$path
)
jsonlite::write_json(info, file.path(out, "versions.json"), auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done\n")
