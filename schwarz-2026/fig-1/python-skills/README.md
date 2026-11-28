# Schwarz et al. 2026, Fig. 1 at E14.5: composition and radial glia pseudotime (rebuild in Python)

A second, independent rebuild of Fig. 1e and Fig. 1h–j of

> Schwarz LA, Dotter C, … Novarino G. **Cortical development dynamics across autism spectrum
> disorder mouse models.** *Nature* (2026). doi:[10.1038/s41586-026-10679-1](https://doi.org/10.1038/s41586-026-10679-1)

from the authors' public data (GEO [GSE328363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE328363)),
written in Python by following three analysis skills (`single-cell-atlas-workflow`,
`single-cell-condition-comparison`, `single-cell-pseudotime`). It sits next to the R rebuild in
[`../pseudotime`](../pseudotime) so the two can be compared. Method choices are ours, not the authors';
R is used only to open the `.rds` file.

**Questions.** At E14.5, (1) do the 11 ASD mouse models have fewer cortical plate neurons and more
radial glia (RG) than wild type (Fig. 1e)? (2) Are their RG positioned earlier along the
RG → intermediate progenitor → SVZ → cortical plate path (Fig. 1h–j)?

## Result

| Paper's claim | This rebuild | Verdict |
|---|---|---|
| Fig. 1e: fewer cortical plate cells in mutants | Lower than WT in **11/11** genotypes. NB GLM (sex covariate) nominal p < 0.05: Kdm6b, Hnrnpu, Cul3, Ptchd1; BH < 0.1: Kdm6b (0.015), Hnrnpu (0.038), Cul3 (0.069). Pooled scCODA: cortical plate is the only credible change. | Reproduced |
| Fig. 1e: more RG | Higher than WT in **11/11**. Nominal p < 0.05: Kdm6b, Hnrnpu, Cul3; BH < 0.1: Kdm6b (0.015), Hnrnpu (0.095). | Reproduced |
| Fig. 1j: RG of mutants sit earlier on the path | scFates and Palantir: **11/11** genotypes below WT. Pooled mutants vs WT, one value per animal: Wilcoxon p = 0.038 (scFates) / 0.031 (Palantir); linear model with sex p = 0.11 / 0.075. No single genotype survives BH. scanpy DPT gives the opposite order (see caveat 3). | Direction reproduced, weak per-animal evidence |
| Fig. 1i: bimodal RG pseudotime (RG1/RG2) | One mode near the start with a long tail; no clean valley. | Shape not reproduced |
| Text: mutant RG stay in the proliferating state | Share of each animal's RG in S/G2M is higher in **11/11** genotypes: +6.4 percentage points pooled (linear model with sex, **p = 0.0075**). BH < 0.05 (Wilcoxon): **Kdm6b, Cul3, Hnrnpu**. | Reproduced, method-independent |

| | |
|---|---|
| ![Fig 1e](figures/fig1e_triangle_grid.png) | ![per-animal proportions](figures/per_sample_proportions.png) |
| ![Fig 1h](figures/fig1h_lineage_umaps.png) | ![Fig 1i](figures/fig1i_rg_density.png) |
| ![Fig 1j](figures/fig1j_rg_median_per_sample.png) | ![dividing RG](figures/rg_percent_dividing_per_sample.png) |

Triangle size in the Fig. 1e grid is the difference in **percentage points** of all nuclei. The largest
change is 15.8 points (cortical plate in Kdm6b), which fits the paper's "±15%" key, so the paper's
triangles are most likely percentage-point differences.

## How to read it (caveats)

1. **One extreme control group.** All 11 mutants are compared with the same 6 WT animals, and WT has
   the highest cortical plate share and the lowest RG share of all 12 genotypes. That alone makes every
   comparison point the same way. Using each mutant in turn as a pretend control, the other ten still
   agree in a median of 8 of 10 cases ([`results/e14_shared_control_check.csv`](results/e14_shared_control_check.csv)).
   "11/11 agree" is one observation about six animals, not eleven replications.
2. **Sequencing run and genotype are entangled.** WT animals are in only 3 of the 13 multiplexed runs,
   and several genotypes never share a run with WT. Adding run to the model moves p-values a lot
   (cortical plate in Cul3: 0.005 → 0.087; Wac: 0.070 → 0.006). The paper's edgeR model is described
   with sex as the only covariate.
3. **Within RG, pseudotime is mostly the cell cycle.** scFates and Palantir order RG as G2M → S → G1,
   the same as the R rebuild. scanpy DPT, rooted at the highest-scoring RG nucleus (which is in G2M),
   orders them G1 → S → G2M and so reverses the genotype ranking. The per-animal share of dividing RG
   avoids this choice and is the cleanest test of the "stay proliferative" claim.
4. **Composition p-values here are not edgeR.** The per-cell-type test is a negative-binomial GLM in
   statsmodels (count ~ sex + genotype, offset log total nuclei, 72 animals), with scCODA as the
   compositional check (reference cell type chosen automatically: Layer I Cajal–Retzius, the same as
   the paper; FDR 0.1 here vs 0.05/0.01 in the paper). Expect the same direction and similar ranking as
   edgeR, not identical numbers.
5. **Labels and RNA only.** Cell types are the authors' `final_annotation`; the GEO object has no ATAC
   or WNN graph, so the lineage embedding is rebuilt from RNA (3,000 HVGs, PCA, Harmony across runs).
6. **Animals are the replicates.** All tests use one value per animal. Ptchd1 (X-linked) has 3 male
   animals; WT has 6.

## Agreement with the R rebuild

From [`results/compare_with_r_rebuild.tsv`](results/compare_with_r_rebuild.tsv) (written by `08_compare_with_r.py`):

- Same 72 animals and identical RG counts per animal.
- Per-animal median RG pseudotime vs R Slingshot: Spearman **0.79** (scFates) and **0.80** (Palantir);
  scanpy DPT **−0.56** (caveat 3).
- The R rebuild's per-animal RG2 fraction vs this rebuild's share of dividing RG: Spearman **−0.71**,
  as expected if RG2 is the non-dividing (G1) state.
- Both rebuilds find all 11 mutants below WT. The R rebuild's pooled per-animal test is stronger
  (p = 0.019 with Slingshot, 0.008 with its own diffusion pseudotime); here it is 0.038–0.11 depending
  on method and test.

## Pipeline

| Script | Does | Time (2 CPUs) |
|---|---|---|
| `config.py` | paths (data outside the repo, `work/` git-ignored) | |
| `00_export_seurat.R` | read the `.rds`, export raw counts (binary sparse) + metadata | ~2 min, ~6 GB RAM peak |
| `01_build_adata.py` | build the AnnData object (66,969 nuclei × 32,285 genes) | ~1 min |
| `02_composition.py` | per-animal counts, % differences, NB GLM per cell type (± run), pooled test | <1 min |
| `03_composition_sccoda.py` | shared-control check, per-genotype tables, scCODA pooled and per genotype | ~12 min |
| `04_lineage_prep.py` | RG lineage (53,125 nuclei), HVGs, PCA, Harmony, marker and cell-cycle scores, PAGA | ~5 min |
| `05_pseudotime.py` | DPT, Palantir, scFates principal tree (root = top RG marker score), per-animal tests | ~2 min |
| `06_rg_dividing.py` | per-animal share of RG in S/G2M, tests vs WT | <1 min |
| `07_figures.py` | all figures | ~1 min |
| `08_compare_with_r.py` | agreement with `../pseudotime` | <1 min |

### Run it

```bash
# data outside the repo (same default as the R rebuild: ../../../../data)
mkdir -p data && curl -fLo data/GSE328363_cx_e14_diet_seurat_RNA_assay.rds \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE328nnn/GSE328363/suppl/GSE328363_cx_e14_diet_seurat_RNA_assay.rds
export SCHWARZ_DATA_DIR=$PWD/data
```

```bash
cd schwarz-2026/fig-1/python-skills
pip install -r requirements.txt
Rscript 00_export_seurat.R "$SCHWARZ_DATA_DIR/GSE328363_cx_e14_diet_seurat_RNA_assay.rds" work/e14
for s in 01_build_adata 02_composition 03_composition_sccoda 04_lineage_prep 05_pseudotime 06_rg_dividing 07_figures 08_compare_with_r; do python $s.py; done
```

Tested November 2026 with Python 3.13, scanpy 1.12.6 (scanpy 1.13 breaks scFates), anndata 0.13,
harmonypy 2.1, palantir 1.4.6, scFates 1.2.8 (200 nodes, `ppt_sigma` 0.025, `ppt_lambda` 100, 5
multiscale components), pertpy 1.5 with the JAX extra (scCODA), statsmodels; R 4.3.3 with Seurat 5.0.1
for the export only. Small result tables are in `results/`; large intermediates (including the per-cell
pseudotime table) go to `work/`.
