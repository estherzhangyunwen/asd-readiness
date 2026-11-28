# Step 2: independent second ordering (diffusion pseudotime, Haghverdi et al. 2016).
#   in : work/harmony_20pcs.rds, work/lineage_cells.rds
#   out: work/dpt.rds, results/method_agreement.tsv
#
# DPT is computed directly (destiny no longer installs cleanly from CRAN deps):
# kNN (SNN) affinity graph -> symmetric normalised transition matrix -> top eigenvectors,
# then DPT(i, root)^2 = sum_k (lambda_k / (1 - lambda_k))^2 (psi_k(i) - psi_k(root))^2.
#
# Root: found by tip detection, without using Slingshot or marker scores. Start from the
# most central intermediate progenitor, then take the RG nuclei farthest from it in
# diffusion space - the RG end of the lineage away from differentiation.

suppressPackageStartupMessages(library(Seurat))
source("config.R")
set.seed(seed)

emb <- readRDS(file.path(work_dir, "harmony_20pcs.rds"))
cells <- readRDS(file.path(work_dir, "lineage_cells.rds"))
stopifnot(identical(rownames(emb), rownames(cells)))

n_sub <- 20000
idx <- unlist(lapply(split(seq_len(nrow(cells)), cells$cell_type), function(i)
  sample(i, round(n_sub * length(i) / nrow(cells)))))
ct <- cells$cell_type[idx]

W <- FindNeighbors(emb[idx, ], k.param = 30, compute.SNN = TRUE, verbose = FALSE)$snn
W <- (W + Matrix::t(W)) / 2
d <- Matrix::rowSums(W)
Dm <- Matrix::Diagonal(x = 1 / sqrt(d))
eg <- RSpectra::eigs_sym(Dm %*% W %*% Dm, k = 11)
lam <- eg$values[-1]
psi <- (eg$vectors / sqrt(d))[, -1]
dc <- sweep(psi, 2, lam / (1 - lam), `*`)
dpt_from <- function(r) sqrt(colSums((t(dc) - dc[r, ])^2))

ip <- which(ct == "Intermediate progenitors")
ip_centre <- ip[which.min(colSums((t(dc[ip, ]) - colMeans(dc[ip, ]))^2))]
from_ip <- dpt_from(ip_centre)
# Medoid of the 50 RG nuclei farthest from the progenitor centre: a single farthest
# nucleus can be a stray outlier (we hit one sitting mid-lineage in the UMAP).
rg_i <- which(ct == "RG")
far <- rg_i[order(-from_ip[rg_i])][1:50]
root <- far[which.min(colSums((t(dc[far, ]) - apply(dc[far, ], 2, median))^2))]
dpt <- dpt_from(root)

out <- data.frame(cell = rownames(cells)[idx], pt_dpt = dpt)
saveRDS(out, file.path(work_dir, "dpt.rds"))

sl <- cells$pseudotime[idx]
agree <- rbind(
  data.frame(cells = "all lineage", n = length(idx), spearman = cor(sl, dpt, method = "spearman")),
  do.call(rbind, lapply(levels(ct), function(k) data.frame(
    cells = k, n = sum(ct == k), spearman = cor(sl[ct == k], dpt[ct == k], method = "spearman")))))
print(agree, digits = 3)
write.table(agree, file.path(res_dir, "method_agreement.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
