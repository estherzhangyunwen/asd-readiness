# Step 1: subset the E14.5 RG lineage, embed it, and order cells.
#   in : GSE328363_cx_e14_diet_seurat_RNA_assay.rds (GEO)
#   out: work/lineage_cells.rds  (one row per nucleus: labels, scores, phase, pseudotime)
#        work/harmony_20pcs.rds, work/slingshot.rds, results/root_check.tsv
#
# Method choices (the paper's Methods were not available to us; see README):
#   * RNA only. The GEO object has no ATAC or WNN graph, so we rebuild PCA on the
#     lineage and correct the 13 multiplexed runs with Harmony.
#   * Slingshot on Harmony PCs, clusters = authors' cell types, start = RG.
#   * A second, independent method (diffusion pseudotime) is in 02_diffusion_check.R.

suppressPackageStartupMessages({
  library(Seurat); library(harmony); library(slingshot)
})
source("config.R")
set.seed(seed)
t0 <- Sys.time()
msg <- function(...) message(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ...)

# ---- load and subset ------------------------------------------------------------
msg("reading ", e14_rds)
obj <- readRDS(e14_rds)
obj <- UpdateSeuratObject(obj)
stopifnot(all(lineage_types %in% obj$final_annotation))

# The published UMAP was built on an assay that is not in the GEO object, which breaks
# subset(). Keep its coordinates as metadata and drop the reduction.
obj$UMAP_1 <- Embeddings(obj, "umap")[, 1]
obj$UMAP_2 <- Embeddings(obj, "umap")[, 2]
obj[["umap"]] <- NULL

lin <- subset(obj, cells = colnames(obj)[obj$final_annotation %in% lineage_types])
rm(obj); invisible(gc())
lin$cell_type <- factor(unname(lineage_labels[as.character(lin$final_annotation)]), levels = lineage_labels)
lin$genotype  <- factor(unname(lin$genotype), levels = genotype_levels)
msg("lineage nuclei: ", ncol(lin)); print(table(lin$cell_type))

# ---- embed -------------------------------------------------------------------------
# The `data` layer is already log-normalised; recompute HVGs on the lineage only.
lin <- FindVariableFeatures(lin, nfeatures = 2000, verbose = FALSE)
lin <- ScaleData(lin, verbose = FALSE)
lin <- RunPCA(lin, npcs = 30, seed.use = seed, verbose = FALSE)
lin <- RunHarmony(lin, group.by.vars = "multiplex_id", reduction.use = "pca",
                  dims.use = 1:30, verbose = FALSE)
msg("PCA + Harmony done")

# ---- scores: markers and cell cycle ---------------------------------------------------
present <- function(g) intersect(g, rownames(lin))
lin <- AddModuleScore(lin, features = lapply(markers, present), name = "mk", seed = seed)
names(lin@meta.data)[match(paste0("mk", seq_along(markers)), names(lin@meta.data))] <-
  paste0(names(markers), "_score")

# Seurat's human cell-cycle genes -> mouse symbols by case (standard approximation)
to_mouse <- function(g) present(paste0(substr(g, 1, 1), tolower(substring(g, 2))))
s_genes <- to_mouse(cc.genes.updated.2019$s.genes)
g2m_genes <- to_mouse(cc.genes.updated.2019$g2m.genes)
msg(sprintf("cell-cycle genes found: S %d, G2M %d", length(s_genes), length(g2m_genes)))
lin <- CellCycleScoring(lin, s.features = s_genes, g2m.features = g2m_genes)

# ---- Slingshot ------------------------------------------------------------------------
emb <- Embeddings(lin, "harmony")[, 1:20]
msg("running slingshot")
sds <- slingshot(emb, clusterLabels = as.character(lin$cell_type),
                 start.clus = "RG", approx_points = 200)
print(slingLineages(sds))
pt_raw <- slingPseudotime(sds, na = FALSE)
w <- slingCurveWeights(sds)
# One pseudotime per cell: weighted average over lineages (identical if only one lineage)
lin$pt_slingshot_raw <- rowSums(pt_raw * w) / pmax(rowSums(w), 1e-12)
saveRDS(sds, file.path(work_dir, "slingshot.rds"))

# Rescale so the lineage spans roughly 0..1 (1st-99th percentile). Units are arbitrary.
q <- quantile(lin$pt_slingshot_raw, c(0.01, 0.99))
lin$pseudotime <- (lin$pt_slingshot_raw - q[1]) / (q[2] - q[1])
msg("slingshot done")

# ---- Root check: earliest cells should look like apical progenitors ---------------------------
lin$pt_decile <- cut(rank(lin$pseudotime) / ncol(lin), seq(0, 1, 0.1), labels = 1:10)
root_check <- aggregate(cbind(progenitor_score, intermediate_score, neuron_score) ~ pt_decile,
                        data = lin@meta.data, FUN = mean)
root_check$top_cell_type <- tapply(as.character(lin$cell_type), lin$pt_decile,
                                   function(x) names(which.max(table(x))))
print(root_check)
write.table(root_check, file.path(res_dir, "root_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- save per-cell table and the embedding (used by 02_diffusion_check.R) --------------------------
keep <- c("sample_id", "sample_name", "genotype", "sex", "multiplex_id", "cell_type",
          "final_annotation", "predicted.loo_E14_Cluster_merged",
          "progenitor_score", "intermediate_score", "neuron_score",
          "S.Score", "G2M.Score", "Phase", "pt_slingshot_raw", "pseudotime",
          "UMAP_1", "UMAP_2")
cells <- lin@meta.data[, keep]
saveRDS(cells, file.path(work_dir, "lineage_cells.rds"))
saveRDS(emb, file.path(work_dir, "harmony_20pcs.rds"))

# Expression of a few markers along pseudotime, for the trend plot in step 2
genes <- present(c("Pax6", "Hes5", "Eomes", "Neurog2", "Neurod2", "Tbr1", "Bcl11b", "Mki67"))
saveRDS(t(as.matrix(GetAssayData(lin, layer = "data")[genes, ])),
        file.path(work_dir, "marker_expr.rds"))
msg("done")
