"""Fig. 1e-style composition analysis at E14.5, following the single-cell-condition-comparison skill (Python path)."""
import numpy as np, pandas as pd, anndata as ad
import statsmodels.api as sm, statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

from config import RES as OUT, E14_H5AD
a = ad.read_h5ad(E14_H5AD, backed="r")
obs = a.obs.copy()
FIG1E = ["Cortical hem", "Cortical Plate", "Ganglionic eminences", "int Progenitors", "Interneurons MGE",
         "Layer I (Cajal-Retzius)", "RG", "SVZ (migrating)", "SVZ (proliferating)"]
GENOS = ["Ash1l+/-", "Bckdk-/-", "Cul3+/-", "Hnrnpu+/-", "Kdm6b+/-", "Kmt5b+/-", "Ptchd1-/y",
         "Setd5+/-", "Trip12+/-", "Usp7+/-", "Wac+/-"]

# ---- Step 1: design check + per-sample tables (unit = animal) ----
meta = obs.groupby("sample_id", observed=True).agg(genotype=("genotype", "first"), sex=("sex", "first"),
                                                   run=("multiplex_id", "first")).astype(str)
assert obs.groupby("sample_id", observed=True)["genotype"].nunique().max() == 1
counts = pd.crosstab(obs["sample_id"], obs["final_annotation"]).loc[meta.index]
counts.columns = counts.columns.astype(str)
props = counts.div(counts.sum(1), axis=0)
counts.join(meta).to_csv(f"{OUT}/e14_counts_per_sample.csv")
print("genotype x sex:\n", pd.crosstab(meta.genotype, meta.sex))

# ---- descriptive effect sizes vs WT (two definitions, because the paper's exact one is ambiguous) ----
mean_prop = props.join(meta[["genotype"]]).groupby("genotype").mean()
pp_diff = 100 * (mean_prop - mean_prop.loc["WT"])                       # percentage points
rel_diff = 100 * (mean_prop / mean_prop.loc["WT"] - 1)                  # relative % change
pp_diff.loc[GENOS, FIG1E].round(2).to_csv(f"{OUT}/e14_effect_pct_points.csv")
rel_diff.loc[GENOS, FIG1E].round(1).to_csv(f"{OUT}/e14_effect_relative_pct.csv")

# ---- per-cell-type NB GLM, dispersion estimated per cell type (72 samples), sex covariate as in the paper ----
df = counts.join(meta)
df["total"] = counts.sum(1)
df["genotype"] = pd.Categorical(df["genotype"], categories=["WT"] + GENOS)
rows = []
for ct in FIG1E:
    for formula, label in [(f"Q('{ct}') ~ sex + genotype", "sex"), (f"Q('{ct}') ~ sex + run + genotype", "sex+run")]:
        try:
            m = smf.negativebinomial(formula, data=df, offset=np.log(df["total"])).fit(disp=0, maxiter=500)
            for g in GENOS:
                k = f"genotype[T.{g}]"
                rows.append({"model": label, "cell_type": ct, "genotype": g, "log_fc": m.params[k],
                             "p": m.pvalues[k], "alpha": m.params["alpha"]})
        except Exception as e:
            print("fit failed", ct, label, e)
nb = pd.DataFrame(rows)
for lab, sub in nb.groupby("model"):
    nb.loc[sub.index, "p_adj_BH"] = multipletests(sub["p"].fillna(1), method="fdr_bh")[1]
nb.to_csv(f"{OUT}/e14_nbglm_per_genotype.csv", index=False)
main = nb[nb.model == "sex"]
print("\nNB GLM (sex covariate): nominal P<0.1:", int((main.p < 0.1).sum()), "/", len(main),
      "| P<0.01:", int((main.p < 0.01).sum()), "| BH<0.1:", int((main.p_adj_BH < 0.1).sum()))
print("dispersion (alpha) per cell type:", main.groupby("cell_type").alpha.first().round(3).to_dict())

# ---- pooled 'all mutants vs WT' (convergence claim) ----
df["mutant"] = (df["genotype"] != "WT").astype(int)
pooled = []
for ct in FIG1E:
    m = smf.negativebinomial(f"Q('{ct}') ~ sex + mutant", data=df, offset=np.log(df["total"])).fit(disp=0, maxiter=500)
    pooled.append({"cell_type": ct, "log_fc_mut_vs_wt": m.params["mutant"], "p": m.pvalues["mutant"]})
pooled = pd.DataFrame(pooled); pooled["p_adj_BH"] = multipletests(pooled.p, method="fdr_bh")[1]
pooled.to_csv(f"{OUT}/e14_nbglm_pooled_mutants.csv", index=False)
print("\npooled mutants vs WT:\n", pooled.round(4).to_string(index=False))

# ---- direction consistency across the 11 genotypes ----
sign = np.sign(pp_diff.loc[GENOS, FIG1E])
print("\n# genotypes up / down vs WT:\n", pd.DataFrame({"up": (sign > 0).sum(), "down": (sign < 0).sum()}).to_string())
