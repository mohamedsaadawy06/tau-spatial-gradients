library(SpatialExperiment)
library(Seurat)
library(Matrix)

data_dir <- "C:/Users/MM/Desktop/gene-tau coppling/data"

# =========== 1. Visium_SPG_AD ===========
cat("=== 1. Visium_SPG_AD ===\n")
load(file.path(data_dir, "Visium_SPG_AD_spe_wholegenome.Rdata"))
cat("Spots:", ncol(spe), "x Genes:", nrow(spe), "\n")

cnt <- counts(spe)  # dgCMatrix
out <- file.path(data_dir, "visium_spg_ad")
dir.create(out, showWarnings = FALSE)

# Write count matrix as MTX (genes x spots)
writeMM(cnt, file.path(out, "counts.mtx"))

# Write barcodes and gene names
writeLines(colnames(spe), file.path(out, "barcodes.txt"))
writeLines(rownames(spe), file.path(out, "genes.txt"))

# Write metadata
write.csv(as.data.frame(colData(spe)), file.path(out, "metadata.csv"), row.names = FALSE)

coords <- as.matrix(spatialCoords(spe))
write.csv(coords, file.path(out, "spatial_coords.csv"), row.names = FALSE)

cat("Visium_SPG_AD MTX written\n")
rm(spe, cnt, coords)
gc()

# =========== 2. GSE233208 ===========
cat("\n=== 2. GSE233208 ===\n")
seu <- readRDS(gzfile(file.path(data_dir, "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz")))
cat("Cells:", ncol(seu), "x Genes:", nrow(seu), "\n")

out2 <- file.path(data_dir, "gse233208")
dir.create(out2, showWarnings = FALSE)

cnt2 <- GetAssayData(seu, slot = "counts")
writeMM(cnt2, file.path(out2, "counts.mtx"))
writeLines(colnames(seu), file.path(out2, "barcodes.txt"))
writeLines(rownames(seu), file.path(out2, "genes.txt"))

meta <- seu@meta.data
if (length(seu@images) > 0) {
    coords2 <- GetTissueCoordinates(seu)
    for (cn in colnames(coords2)) {
        meta[[cn]] <- coords2[[cn]]
    }
    cat("Spatial coords added\n")
}
write.csv(meta, file.path(out2, "metadata.csv"), row.names = TRUE)

cat("GSE233208 MTX written\n")

cat("\n=== DONE ===\n")
