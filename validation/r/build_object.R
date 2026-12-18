# Build the pbmc3k reference object with the standard Seurat workflow and
# export everything the Python side needs.
#
# Usage: Rscript build_object.R <input_dir> <output_dir>
#   input_dir holds counts.mtx (genes x cells), genes.txt, barcodes.txt, celltype.csv

suppressMessages({
  library(Seurat)
  library(Matrix)
  library(hdf5r)
})

args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

counts <- as(readMM(file.path(in_dir, "counts.mtx")), "CsparseMatrix")
rownames(counts) <- make.unique(readLines(file.path(in_dir, "genes.txt")))
colnames(counts) <- readLines(file.path(in_dir, "barcodes.txt"))

obj <- CreateSeuratObject(counts = counts, project = "pbmc3k")
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)
obj <- RunPCA(obj, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:10, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:10, verbose = FALSE)
obj <- RunTSNE(obj, dims = 1:10)

ct <- read.csv(file.path(in_dir, "celltype.csv"), row.names = 1)
ct_levels <- c("CD4 T cells", "CD14+ Monocytes", "B cells", "CD8 T cells", "NK cells",
               "FCGR3A+ Monocytes", "Dendritic cells", "Megakaryocytes")
obj$cell_type <- factor(ct[colnames(obj), "cell_type"], levels = ct_levels)
set.seed(7)
obj$condition <- factor(sample(c("ctrl", "stim"), ncol(obj), replace = TRUE), levels = c("ctrl", "stim"))

saveRDS(obj, file.path(out_dir, "pbmc3k.rds"))

get_layer <- function(object, name) {
  if (packageVersion("SeuratObject") >= "5.0.0") GetAssayData(object, layer = name) else GetAssayData(object, slot = name)
}

h5 <- H5File$new(file.path(out_dir, "pbmc3k_export.h5"), mode = "w")
write_sparse <- function(name, m) {
  g <- h5$create_group(name)
  g[["i"]] <- m@i
  g[["p"]] <- m@p
  g[["x"]] <- m@x
  g[["dim"]] <- dim(m)
}
write_sparse("counts", get_layer(obj, "counts"))
write_sparse("data", get_layer(obj, "data"))
vf <- VariableFeatures(obj)
h5[["scale_data"]] <- as.matrix(get_layer(obj, "scale.data")[vf, ])
h5[["scale_features"]] <- vf
h5[["features"]] <- rownames(obj)
h5[["cells"]] <- colnames(obj)
for (r in c("pca", "umap", "tsne")) {
  h5[[paste0("emb_", r)]] <- Embeddings(obj, r)
  h5[[paste0("key_", r)]] <- Key(obj[[r]])
}
h5[["pca_stdev"]] <- Stdev(obj, "pca")
h5[["pca_loadings"]] <- Loadings(obj, "pca")
h5[["pca_loading_features"]] <- rownames(Loadings(obj, "pca"))
h5$close_all()

meta <- obj[[]]
meta$ident <- Idents(obj)
write.csv(meta, file.path(out_dir, "meta.csv"))
levs <- lapply(meta[sapply(meta, is.factor)], levels)
jsonlite::write_json(levs, file.path(out_dir, "factor_levels.json"), auto_unbox = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("cells:", ncol(obj), " features:", nrow(obj), " clusters:", nlevels(Idents(obj)), "\n")
