# Usage (from this folder):  Rscript 00_export_seurat.R "$SCHWARZ_DATA_DIR/GSE328363_cx_e14_diet_seurat_RNA_assay.rds" work/e14
# Read a Seurat .rds (untrusted download) and export raw counts as binary CSC + metadata/embeddings as CSV.
# Memory-frugal: drops the normalized layer and the Seurat object before writing; writes x in chunks.
args <- commandArgs(trailingOnly = TRUE); rds <- args[1]; out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressMessages({library(Seurat); library(Matrix)})
obj <- readRDS(rds)
write.csv(obj@meta.data, file.path(out, "obs.csv"))
for (r in Reductions(obj)) write.csv(Embeddings(obj, r), file.path(out, paste0("obsm_", r, ".csv")))
m <- LayerData(obj, assay = "RNA", layer = "counts")
rm(obj); invisible(gc())
cat("class:", class(m), "| dim:", dim(m), "| nnz:", length(m@x), "| integer-valued:", all(m@x == round(m@x)), "\n")
writeLines(as.character(dim(m)), file.path(out, "dim.txt"))
writeLines(rownames(m), file.path(out, "genes.txt"))
writeLines(colnames(m), file.path(out, "barcodes.txt"))
writeBin(m@p, file.path(out, "p.bin"), size = 4)
con_i <- file(file.path(out, "i.bin"), "wb"); con_x <- file(file.path(out, "x.bin"), "wb")
n <- length(m@x); step <- 2e7
for (s in seq(1, n, by = step)) {
  e <- min(n, s + step - 1)
  writeBin(m@i[s:e], con_i, size = 4); writeBin(m@x[s:e], con_x, size = 4)
}
close(con_i); close(con_x)
cat("export done\n")
