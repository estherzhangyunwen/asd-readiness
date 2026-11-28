# Schwarz et al. 2026, Fig. 1h–j: radial glia lineage pseudotime (rebuild in R)

An independent rebuild of Fig. 1h–j of

> Schwarz LA, Dotter C, … Novarino G. **Cortical development dynamics across autism spectrum
> disorder mouse models.** *Nature* (2026). doi:[10.1038/s41586-026-10679-1](https://doi.org/10.1038/s41586-026-10679-1)

from the authors' public data (GEO [GSE328363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE328363)).
The paper's Methods were not available to us while writing this, so the method choices
below are ours, not the authors'. Treat this as a reanalysis, not a reproduction of their code.

**Question.** At E14.5, are radial glia (RG) in 11 ASD mouse models positioned earlier along
the RG → intermediate progenitor → SVZ → cortical plate path than in wild type?

## Result

Yes, in the same direction and with nearly the same ranking as the paper.

- **Every one of the 11 mutants** has a lower median RG pseudotime per animal than WT.
- **All mutants pooled vs WT** (one value per animal, 72 animals, linear model with sex):
  estimate −0.017, **p = 0.019** (Wilcoxon p = 0.015). With the second, independent
  ordering (diffusion pseudotime) the shift holds: **p = 0.008**.
- **Largest shifts:** Setd5, Kmt5b, Cul3, Kdm6b, Hnrnpu. **Smallest:** Usp7, Ash1l, Bckdk, Ptchd1.
  The paper's Fig. 1j has Hnrnpu, Setd5, Kmt5b, Kdm6b, Cul3 lowest and Ash1l, Ptchd1, Bckdk
  closest to WT.
- **Per genotype**, nominal p < 0.05 for Setd5, Kmt5b, Cul3 and Kdm6b (per-animal linear
  model). None survive Benjamini–Hochberg correction across the 11 mutants (adjusted
  p ≈ 0.11). With about 6 animals per group, single-genotype tests are underpowered;
  the pooled effect is the robust claim.

| | |
|---|---|
| ![Fig 1h](figures/fig1h_umap.png) | |
| ![Fig 1i](figures/fig1i_density.png) | ![Fig 1j](figures/fig1j_per_animal.png) |

Full table: [`results/stats_mutant_vs_wt.tsv`](results/stats_mutant_vs_wt.tsv);
one row per animal: [`results/per_animal_rg_pseudotime.tsv`](results/per_animal_rg_pseudotime.tsv).

## How to read it (caveats)

1. **Pseudotime is position, not time.** "Earlier" means RG transcriptomes sit closer to
   the start of the inferred path. It does not mean differentiation takes longer by any
   number of hours. Units are arbitrary (we scale the lineage to about 0–1).
2. **Within RG, the axis is largely the cell cycle.** RG pseudotime runs G2M → S → G1
   ([`figures/qc_methods_and_phase.png`](figures/qc_methods_and_phase.png)). A mutant
   "delay" is therefore partly a shift toward cycling (G2M/S) RG states. That is
   consistent with the paper's proliferation-to-differentiation reading, but it should be
   tested directly (for example per-animal phase fractions, or EdU labelling).
3. **RG1/RG2 split differs from the paper.** The paper splits RG at the valley of a
   clearly bimodal density. In this RNA-only rebuild the RG density has an early shoulder
   and one main peak, with no clean valley. We fit a 2-component Gaussian mixture and cut
   where the components are equally likely (pseudotime 0.24; RG1 62% / RG2 38%). RG1 is
   G2M/S; RG2 holds all G1 nuclei. The per-animal RG2 fraction is lower in mutants
   (0.44–0.50 vs 0.53 in WT), but the split is a modelling choice, so the median
   pseudotime is the primary measure.
4. **Animals are the replicates.** All tests use one value per animal, or a mixed model
   with a random intercept per animal. Ptchd1 (X-linked) has only 3 animals, all male.
   WT has 6. A rank test with 6 vs 6 animals cannot go below p ≈ 0.002.
5. **RNA only.** The GEO object has no ATAC or WNN graph, so the embedding is rebuilt from
   RNA (lineage HVGs, PCA, Harmony across the 13 multiplexed runs). The published UMAP
   coordinates are kept for plotting only.

## Checks that passed

- **Root direction:** the first pseudotime deciles are RG with the highest progenitor score.
  Intermediate progenitors peak at decile 4, then SVZ, then cortical plate
  ([`results/root_check.tsv`](results/root_check.tsv)).
- **Marker trends:** Pax6, Hes5 and Mki67 fall; Eomes and Neurog2 peak in intermediate
  progenitors; Neurod2, Bcl11b and Tbr1 rise
  ([`figures/qc_marker_trends.png`](figures/qc_marker_trends.png)).
- **Two methods agree:** Slingshot vs diffusion pseudotime, Spearman 0.99 over the lineage
  and 0.97 within RG alone ([`results/method_agreement.tsv`](results/method_agreement.tsv)).
  The diffusion root is chosen by tip detection, without using Slingshot or marker scores.

## Pipeline

| Script | Does | Time |
|---|---|---|
| `config.R` | paths, cell types, markers, colours | |
| `01_build_trajectory.R` | subset the RG lineage (53,125 nuclei), HVGs, PCA, Harmony, marker and cell-cycle scores, Slingshot | ~10 min |
| `02_diffusion_check.R` | diffusion pseudotime on a 20k subsample, tip-detected root, agreement with Slingshot | ~1 min |
| `03_figures_and_stats.R` | RG1/RG2 split, Fig. 1h–j, QC plots, per-animal statistics | ~1 min |

**Lineage** = the authors' `final_annotation` labels `RG`, `int Progenitors`,
`SVZ (migrating)`, `Cortical Plate`, as drawn in Fig. 1h.

### Run it

```bash
# data (570 MB) outside the repo; default location is ../../../../data
mkdir -p data && curl -fLo data/GSE328363_cx_e14_diet_seurat_RNA_assay.rds \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE328nnn/GSE328363/suppl/GSE328363_cx_e14_diet_seurat_RNA_assay.rds
export SCHWARZ_DATA_DIR=$PWD/data
```

```bash
cd schwarz-2026/fig-1/pseudotime && Rscript 01_build_trajectory.R && Rscript 02_diffusion_check.R && Rscript 03_figures_and_stats.R
```

Tested with R 4.5.2, Seurat 5, slingshot and harmony from Bioconductor 3.22 / CRAN
(November 2026). Needs: Seurat, harmony, slingshot, DelayedMatrixStats, RSpectra, mclust,
lme4, lmerTest, ggplot2, patchwork. Large intermediates go to `work/` (git-ignored).
