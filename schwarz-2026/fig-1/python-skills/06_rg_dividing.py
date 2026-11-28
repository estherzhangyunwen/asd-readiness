"""Method-independent check: per-animal share of RG in S/G2M (dividing), and its link to RG pseudotime."""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests
from config import RES as OUT, CELLS_PT
GENOS = ["Ash1l+/-", "Bckdk-/-", "Cul3+/-", "Hnrnpu+/-", "Kdm6b+/-", "Kmt5b+/-", "Ptchd1-/y",
         "Setd5+/-", "Trip12+/-", "Usp7+/-", "Wac+/-"]
o = pd.read_csv(CELLS_PT, index_col=0)
rg = o[o.cell_type == "RG"].copy()
rg["cycling"] = rg["phase"].isin(["S", "G2M"])
ps = rg.groupby("sample_id").agg(frac_cycling=("cycling", "mean"), frac_G2M=("phase", lambda x: (x == "G2M").mean()),
                                 median_t=("t", "median"), median_palantir=("palantir_pseudotime", "median"),
                                 median_dpt=("dpt_pseudotime", "median"), genotype=("genotype", "first"),
                                 sex=("sex", "first"), run=("multiplex_id", "first"), n_rg=("t", "size"))
ps.to_csv(f"{OUT}/e14_rg_cycling_per_sample.csv")
print("per-animal correlation with share of RG dividing (Spearman):",
      {k: round(spearmanr(ps.frac_cycling, ps[k]).statistic, 2) for k in ["median_t", "median_palantir", "median_dpt"]})
ps["g"] = pd.Categorical(ps.genotype, categories=["WT"] + GENOS)
ols = smf.ols("frac_cycling ~ sex + g", data=ps).fit()
wt = ps.loc[ps.genotype == "WT", "frac_cycling"]
rows = []
for g in GENOS:
    x = ps.loc[ps.genotype == g, "frac_cycling"]
    rows.append({"genotype": g, "n": len(x), "median_frac_cycling": x.median(), "WT_median": wt.median(),
                 "diff_pp": 100 * (x.median() - wt.median()), "p_mannwhitney": mannwhitneyu(x, wt).pvalue,
                 "p_ols_sex": ols.pvalues[f"g[T.{g}]"]})
r = pd.DataFrame(rows)
r["p_mw_BH"] = multipletests(r.p_mannwhitney, method="fdr_bh")[1]; r["p_ols_BH"] = multipletests(r.p_ols_sex, method="fdr_bh")[1]
r.to_csv(f"{OUT}/e14_rg_cycling_tests.csv", index=False)
print(r.round(4).sort_values("diff_pp", ascending=False).to_string(index=False))
ps["mutant"] = (ps.genotype != "WT").astype(int)
po = smf.ols("frac_cycling ~ sex + mutant", data=ps).fit()
print("\npooled mutants vs WT: +%.1f pp dividing, OLS p %.3g, Mann-Whitney p %.3g; genotypes above WT: %d/11" % (
      100 * po.params["mutant"], po.pvalues["mutant"],
      mannwhitneyu(ps.loc[ps.mutant == 1, "frac_cycling"], wt).pvalue, int((r.diff_pp > 0).sum())))
