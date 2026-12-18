# More reference plots for the scatter tier: many groups, missing values,
# shuffling, transparency and the raster mode used above 100,000 cells.
# Usage: Rscript reference_easy_extra.R <object.rds> <output_dir>

suppressMessages({
  library(Seurat)
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
source(file.path(script_dir, "dump_lib.R"))

obj <- readRDS(args[1])
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Many groups, which makes ggplot2 wrap the legend into columns.
obj <- FindClusters(obj, resolution = 6, verbose = FALSE)
obj$fine <- obj$seurat_clusters
cat("fine clusters:", nlevels(obj$fine), "\n")
# A grouping with missing values and a plain character column.
grp <- as.character(obj$cell_type)
grp[seq(1, ncol(obj), by = 9)] <- NA
obj$with_na <- grp
obj$letters <- c("b", "A", "c", "B", "a")[as.integer(obj$cell_type) %% 5 + 1]
write.csv(obj[[c("fine", "with_na", "letters")]], file.path(out, "extra_meta.csv"))
jsonlite::write_json(list(fine = levels(obj$fine)), file.path(out, "extra_levels.json"))

dump_plot(DimPlot(obj, group.by = "fine"), "dimplot_fine", out, width = 8, height = 5)
dump_plot(DimPlot(obj, group.by = "fine", label = TRUE) + NoLegend(), "dimplot_fine_label", out, width = 6, height = 5)
dump_plot(DimPlot(obj, group.by = "with_na"), "dimplot_na", out)
dump_plot(DimPlot(obj, group.by = "letters"), "dimplot_letters", out)
dump_plot(DimPlot(obj, shuffle = TRUE), "dimplot_shuffle", out)
dump_plot(DimPlot(obj, shuffle = TRUE, seed = 42, pt.size = 1.5, alpha = 0.4), "dimplot_alpha", out)
dump_plot(DimPlot(obj, group.by = "cell_type", cols = c("B cells" = "red", "NK cells" = "blue")), "dimplot_named_cols", out)
dump_plot(DimPlot(obj, cols = "Set1"), "dimplot_brewer", out)
dump_plot(DimPlot(obj, cols = "polychrome"), "dimplot_polychrome", out)
dump_plot(DimPlot(obj, dims = c(2, 3), reduction = "pca"), "dimplot_pca23", out)
dump_plot(DimPlot(obj, order = TRUE), "dimplot_order_true", out)
dump_plot(FeaturePlot(obj, "PC_1"), "featureplot_pc1", out)
dump_plot(FeaturePlot(obj, "LYZ", cols = c("yellow", "orange", "red")), "featureplot_three_cols", out)
dump_plot(FeaturePlot(obj, "GNLY", alpha = 0.5, pt.size = 1.2), "featureplot_alpha", out)
dump_plot(FeatureScatter(obj, "LYZ", "CST3", shuffle = TRUE, pt.size = 0.5, cols = "Dark2", group.by = "condition"), "featurescatter_shuffle", out)
dump_plot(FeatureScatter(obj, "PC_1", "PC_2", plot.cor = FALSE), "featurescatter_nocor", out)
dump_plot(ElbowPlot(obj, plot_type = "variance"), "elbowplot_variance", out)
dump_plot(ElbowPlot(obj, ndims = 30, plot_type = "cumulative_variance"), "elbowplot_cumulative", out)

# Raster mode. A synthetic object with 150,000 cells and an embedding set by hand.
set.seed(3)
n <- 150000
k <- 12
centers <- cbind(runif(k, -12, 12), runif(k, -12, 12))
cl <- sample(k, n, replace = TRUE, prob = runif(k, 0.3, 1))
emb <- centers[cl, ] + matrix(rnorm(2 * n, sd = 1.3), ncol = 2)
score <- pmax(0, rnorm(n, mean = (cl %% 4), sd = 0.7))
counts <- sparseMatrix(i = sample(5, n, replace = TRUE), j = seq_len(n), x = 1, dims = c(5, n),
                       dimnames = list(paste0("g", 1:5), paste0("c", seq_len(n))))
big <- CreateSeuratObject(counts)
rownames(emb) <- colnames(big)
colnames(emb) <- c("umap_1", "umap_2")
big[["umap"]] <- CreateDimReducObject(emb, key = "umap_", assay = "RNA")
big$cluster <- factor(cl)
big$score <- score
Idents(big) <- "cluster"
write.csv(data.frame(umap_1 = emb[, 1], umap_2 = emb[, 2], cluster = cl, score = score), file.path(out, "big.csv"), row.names = FALSE)
dump_plot(DimPlot(big), "raster_dimplot", out)
dump_plot(DimPlot(big, label = TRUE, pt.size = 2), "raster_dimplot_pt2", out)
dump_plot(FeaturePlot(big, "score"), "raster_featureplot", out)
dump_plot(DimPlot(big, raster = FALSE), "bigvector_dimplot", out, width = 6, height = 5)
# Above 100,000 cells the points of a violin plot become an image, provided ggrastr is installed.
dump_plot(VlnPlot(big, "score"), "raster_vlnplot", out, width = 7, height = 5)
cat("done\n")
