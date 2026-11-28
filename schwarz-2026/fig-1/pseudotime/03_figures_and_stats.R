# Step 3: RG1/RG2 split, Fig. 1h-j panels, QC plots and per-animal statistics.
#   in : work/lineage_cells.rds, work/marker_expr.rds (01), work/dpt.rds (02)
#   out: figures/*.png, results/*.tsv

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(lme4); library(lmerTest); library(mclust)
})
source("config.R")
set.seed(seed)
theme_set(theme_classic(base_size = 11))

cells <- readRDS(file.path(work_dir, "lineage_cells.rds"))
dpt <- readRDS(file.path(work_dir, "dpt.rds"))
cells$pt_dpt <- dpt$pt_dpt[match(rownames(cells), dpt$cell)]
cells$genotype <- factor(cells$genotype, levels = genotype_levels)
cells$sex <- factor(cells$sex)
rg <- subset(cells, cell_type == "RG")

# ---- RG1 / RG2 split ------------------------------------------------------------------------------
# The paper splits RG at the valley of a clearly bimodal density. In this RNA-only rebuild
# the RG density has an early shoulder and one main peak, so there is no clean valley.
# We fit a 2-component Gaussian mixture (pooled over all animals) and cut where the
# posterior of the two components is equal. RG1 = earlier component.
gm <- Mclust(rg$pseudotime, G = 2, verbose = FALSE)
grid <- seq(min(rg$pseudotime), max(rg$pseudotime), length.out = 4000)
post <- predict(gm, grid)$z
mu <- gm$parameters$mean
early <- which.min(mu)
between <- grid > min(mu) & grid < max(mu)
v <- list(cut = grid[between][which.min(abs(post[between, early] - 0.5))], peaks = sort(mu),
          props = gm$parameters$pro[order(mu)])
cat(sprintf("RG mixture: means %.3f / %.3f, weights %.2f / %.2f; split at %.3f\n",
            v$peaks[1], v$peaks[2], v$props[1], v$props[2], v$cut))
cells$rg_state <- ifelse(cells$cell_type != "RG", NA,
                         ifelse(cells$pseudotime < v$cut, "RG1", "RG2"))
rg <- subset(cells, cell_type == "RG")

# How our split relates to cell cycle and to the authors' reference-mapped RG labels
tab_phase <- as.data.frame.matrix(table(rg$rg_state, rg$Phase))
tab_ref <- as.data.frame.matrix(table(rg$rg_state, rg$predicted.loo_E14_Cluster_merged))
print(tab_phase); print(tab_ref[, colSums(tab_ref) > 50, drop = FALSE])
write.table(cbind(state = rownames(tab_phase), tab_phase), file.path(res_dir, "rg_state_by_phase.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Fig. 1h: UMAPs (authors' published UMAP coordinates) ----------------------------------------
pt_ord <- cells[sample(nrow(cells)), ]
base <- ggplot(pt_ord, aes(UMAP_1, UMAP_2)) + coord_equal() +
  theme_void(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5))
grey <- geom_point(data = function(d) d[d$cell_type != "RG", ], colour = "grey85", size = 0.05)
h1 <- base + geom_point(aes(colour = cell_type), size = 0.05) +
  scale_colour_manual(values = lineage_cols, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 2)) + ggtitle("RG lineage")
h2 <- base + geom_point(aes(colour = pseudotime), size = 0.05) +
  scale_colour_viridis_c(limits = c(0, 1), oob = scales::squish) + ggtitle("Slingshot pseudotime")
h3 <- base + grey + geom_point(data = function(d) d[d$cell_type == "RG", ], aes(colour = rg_state), size = 0.05) +
  scale_colour_manual(values = c(RG1 = "#2C5FA8", RG2 = "#F28E2B"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3))) + ggtitle("RG subclasses")
h4 <- base + grey + geom_point(data = function(d) d[d$cell_type == "RG", ], aes(colour = Phase), size = 0.05) +
  scale_colour_manual(values = c(G1 = "#2A9D8F", S = "#2C5FA8", G2M = "#F28E2B"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3))) + ggtitle("Cell-cycle phase (RG)")
ggsave(file.path(fig_dir, "fig1h_umap.png"), h1 + h2 + h3 + h4 + plot_layout(nrow = 1),
       width = 16, height = 5, dpi = 200)

# ---- Fig. 1i: RG pseudotime density by genotype (each curve integrates to 1) ---------------------------
fi <- ggplot(rg, aes(pseudotime, colour = genotype, linewidth = genotype == "WT")) +
  geom_density(adjust = 1) +
  geom_vline(xintercept = v$cut, colour = "grey30") +
  annotate("text", x = v$peaks, y = 0, label = c("RG1", "RG2"), vjust = -0.5) +
  scale_colour_manual(values = genotype_cols, name = "Genotype") +
  scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.5), guide = "none") +
  labs(x = "Pseudotime", y = "Density")
ggsave(file.path(fig_dir, "fig1i_density.png"), fi, width = 6.5, height = 4, dpi = 200)

# ---- Per-animal summaries ----------------------------------------------------------------------------
min_rg <- 20
animals <- do.call(rbind, lapply(split(rg, rg$sample_id), function(d) data.frame(
  sample_id = d$sample_id[1], genotype = d$genotype[1], sex = d$sex[1],
  multiplex_id = d$multiplex_id[1], n_rg = nrow(d),
  median_pt = median(d$pseudotime), frac_rg2 = mean(d$rg_state == "RG2"))))
dropped <- animals[animals$n_rg < min_rg, ]
if (nrow(dropped)) message("dropping animals with < ", min_rg, " RG nuclei: ", paste(dropped$sample_id, collapse = ", "))
animals <- animals[animals$n_rg >= min_rg, ]
animals$genotype <- droplevels(animals$genotype)
write.table(animals, file.path(res_dir, "per_animal_rg_pseudotime.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table(animals$genotype))

# ---- Statistics: each mutant vs WT, with animals as replicates ----------------------------------------
mutants <- setdiff(levels(animals$genotype), "WT")
wt <- animals[animals$genotype == "WT", ]

fit_lm  <- lm(median_pt ~ genotype + sex, data = animals)
fit_frac <- lm(frac_rg2 ~ genotype + sex, data = animals)
rg_fit <- subset(rg, sample_id %in% animals$sample_id)
fit_mm  <- lmer(pseudotime ~ genotype + sex + (1 | sample_id), data = rg_fit)
coef_p <- function(fit, term, col = "Pr(>|t|)") summary(fit)$coefficients[term, c("Estimate", col)]

stats <- do.call(rbind, lapply(mutants, function(g) {
  mt <- animals[animals$genotype == g, ]
  term <- paste0("genotype", g)
  data.frame(
    genotype = g, n_animals = nrow(mt), n_wt = nrow(wt),
    median_pt_wt = median(wt$median_pt), median_pt_mut = median(mt$median_pt),
    wilcox_p = suppressWarnings(wilcox.test(mt$median_pt, wt$median_pt, exact = TRUE)$p.value),
    lm_estimate = coef_p(fit_lm, term)[1], lm_p = coef_p(fit_lm, term)[2],
    mixed_estimate = coef_p(fit_mm, term)[1], mixed_p = coef_p(fit_mm, term)[2],
    frac_rg2_wt = mean(wt$frac_rg2), frac_rg2_mut = mean(mt$frac_rg2),
    frac_rg2_lm_p = coef_p(fit_frac, term)[2])
}))
for (p in c("wilcox_p", "lm_p", "mixed_p", "frac_rg2_lm_p"))
  stats[[sub("_p$", "_padj", p)]] <- p.adjust(stats[[p]], "BH")
# All mutants pooled vs WT (the paper's "convergent delay" claim)
animals$is_mutant <- animals$genotype != "WT"
pooled <- summary(lm(median_pt ~ is_mutant + sex, data = animals))$coefficients["is_mutantTRUE", ]
pooled_w <- wilcox.test(median_pt ~ is_mutant, data = animals)$p.value
stats <- stats[order(stats$lm_estimate), ]
rownames(stats) <- NULL
print(stats, digits = 3)
cat(sprintf("\nAll mutants vs WT (per-animal medians, lm + sex): estimate %.3f, p = %.3g; Wilcoxon p = %.3g\n",
            pooled["Estimate"], pooled["Pr(>|t|)"], pooled_w))
write.table(stats, file.path(res_dir, "stats_mutant_vs_wt.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(sprintf("rg_split_cut\t%.4f", v$cut), sprintf("rg_mixture_means\t%.4f,%.4f", v$peaks[1], v$peaks[2]),
             sprintf("rg_mixture_weights\t%.3f,%.3f", v$props[1], v$props[2]),
             sprintf("pooled_lm_estimate\t%.4f", pooled["Estimate"]), sprintf("pooled_lm_p\t%.4g", pooled["Pr(>|t|)"]),
             sprintf("pooled_wilcox_p\t%.4g", pooled_w)), file.path(res_dir, "summary.tsv"))

# ---- Fig. 1j: per-animal median RG pseudotime ----------------------------------------------------------
ord <- c("WT", stats$genotype[order(stats$median_pt_mut, decreasing = TRUE)])
animals$genotype_ord <- factor(animals$genotype, levels = rev(ord))
fj <- ggplot(animals, aes(median_pt, genotype_ord)) +
  geom_boxplot(aes(fill = genotype == "WT"), outlier.shape = NA, width = 0.7) +
  geom_point(shape = 21, fill = "white", size = 1.6, position = position_jitter(height = 0.12, seed = 1)) +
  geom_vline(xintercept = median(wt$median_pt), linetype = "dashed") +
  scale_fill_manual(values = c(`TRUE` = "grey35", `FALSE` = "grey85"), guide = "none") +
  labs(x = "Median RG pseudotime per animal", y = NULL)
ggsave(file.path(fig_dir, "fig1j_per_animal.png"), fj, width = 4.2, height = 4.5, dpi = 200)

# ---- QC plots ---------------------------------------------------------------------------------------------
expr <- readRDS(file.path(work_dir, "marker_expr.rds"))
sub <- sample(nrow(cells), min(15000, nrow(cells)))
long <- do.call(rbind, lapply(colnames(expr), function(g)
  data.frame(gene = g, pseudotime = cells$pseudotime[sub], expr = expr[sub, g])))
q1 <- ggplot(long, aes(pseudotime, expr)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), colour = "black") +
  facet_wrap(~gene, scales = "free_y", nrow = 2) + labs(y = "log-normalised expression") +
  ggtitle("Marker trends: progenitor genes should fall, neuronal genes rise")
q2 <- ggplot(cells, aes(pseudotime, cell_type, fill = cell_type)) +
  geom_violin(scale = "width") + scale_fill_manual(values = lineage_cols, guide = "none") +
  labs(y = NULL) + ggtitle("Pseudotime by cell type")
dd <- cells[!is.na(cells$pt_dpt), ]
rho <- cor(dd$pseudotime, dd$pt_dpt, method = "spearman")
rho_rg <- with(dd[dd$cell_type == "RG", ], cor(pseudotime, pt_dpt, method = "spearman"))
q3 <- ggplot(dd, aes(pseudotime, pt_dpt, colour = cell_type)) + geom_point(size = 0.1, alpha = 0.3) +
  scale_colour_manual(values = lineage_cols, guide = "none") +
  labs(x = "Slingshot pseudotime", y = "Diffusion pseudotime") +
  ggtitle(sprintf("Slingshot vs diffusion: rho = %.2f (all), %.2f (RG only)", rho, rho_rg))
bins <- ceiling(20 * rank(rg$pseudotime, ties.method = "first") / nrow(rg))   # equal-count bins
q4 <- ggplot(data.frame(bin = bins, Phase = rg$Phase), aes(bin, fill = Phase)) +
  geom_bar(position = "fill") +
  geom_vline(xintercept = mean(rg$pseudotime < v$cut) * 20 + 0.5, linetype = "dashed") +
  scale_fill_manual(values = c(G1 = "#2A9D8F", S = "#2C5FA8", G2M = "#F28E2B")) +
  labs(x = "RG pseudotime, 20 equal-count bins (early -> late); dashed = RG1/RG2 split",
       y = "Fraction of RG nuclei") +
  ggtitle("Cell-cycle phase along RG pseudotime")
ggsave(file.path(fig_dir, "qc_marker_trends.png"), q1, width = 10, height = 5, dpi = 200)
ggsave(file.path(fig_dir, "qc_methods_and_phase.png"), (q2 | q3) / q4, width = 11, height = 8, dpi = 200)
cat(sprintf("Spearman(slingshot, DPT) = %.3f on %d nuclei; RG only %.3f\n", rho, nrow(dd), rho_rg))

# ---- Robustness: does the mutant shift hold with the diffusion ordering too? ----------------------------
rg_d <- subset(cells, cell_type == "RG" & !is.na(pt_dpt) & sample_id %in% animals$sample_id)
an_d <- aggregate(pt_dpt ~ sample_id + genotype + sex, data = rg_d, FUN = median)
an_d$is_mutant <- an_d$genotype != "WT"
rob <- summary(lm(pt_dpt ~ is_mutant + sex, data = an_d))$coefficients["is_mutantTRUE", ]
cat(sprintf("Diffusion pseudotime, all mutants vs WT (per-animal medians): estimate %.3f, p = %.3g\n",
            rob["Estimate"], rob["Pr(>|t|)"]))
cat(sprintf("dpt_pooled_lm_estimate\t%.4f\ndpt_pooled_lm_p\t%.4g\n", rob["Estimate"], rob["Pr(>|t|)"]),
    file = file.path(res_dir, "summary.tsv"), append = TRUE)
