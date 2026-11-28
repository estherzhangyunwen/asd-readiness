"""Stage B: pseudotime (DPT, Palantir, scFates principal tree) + per-sample comparison (skill: single-cell-pseudotime)."""
import numpy as np, pandas as pd, scanpy as sc, anndata as ad, time
import statsmodels.formula.api as smf
from scipy.stats import spearmanr, mannwhitneyu
from statsmodels.stats.multitest import multipletests

from config import RES as OUT, LINEAGE_PREP, LINEAGE_PT, CELLS_PT
lin = ad.read_h5ad(LINEAGE_PREP)
for k in ["counts"]:
    del lin.layers[k]
GENOS = ["Ash1l+/-", "Bckdk-/-", "Cul3+/-", "Hnrnpu+/-", "Kdm6b+/-", "Kmt5b+/-", "Ptchd1-/y",
         "Setd5+/-", "Trip12+/-", "Usp7+/-", "Wac+/-"]

# ---- Step 2: root by biology = RG-labelled nucleus with the highest RG marker score ----
rg_mask = (lin.obs["cell_type"] == "RG").to_numpy()
root_idx = int(np.flatnonzero(rg_mask)[np.argmax(lin.obs["RG_score"].to_numpy()[rg_mask])])
root_cell = lin.obs_names[root_idx]
print("root:", root_cell, lin.obs.loc[root_cell, ["cell_type", "RG_score", "phase"]].to_dict())

# ---- Step 3a: DPT ----
t0 = time.time()
lin.uns["iroot"] = root_idx
sc.tl.diffmap(lin, n_comps=15)
sc.tl.dpt(lin, n_dcs=10)
print(f"DPT done {time.time()-t0:.0f}s")

# ---- Step 3b: Palantir (paper: Palantir latent space, then SimplePPT on first 5 components) ----
import palantir
t0 = time.time()
palantir.utils.run_diffusion_maps(lin, n_components=10, pca_key="X_pca_harmony", seed=0)
palantir.utils.determine_multiscale_space(lin)
palantir.core.run_palantir(lin, early_cell=root_cell, num_waypoints=500, seed=20, n_jobs=2)
print(f"Palantir done {time.time()-t0:.0f}s")

# ---- Step 3c: scFates principal tree on the Palantir space ----
import scFates as scf
t0 = time.time()
scf.tl.tree(lin, method="ppt", Nodes=200, use_rep="DM_EigenVectors_multiscaled", ndims_rep=5,
            ppt_lambda=100, ppt_sigma=0.025, ppt_nsteps=200, seed=1)
scf.tl.root(lin, "RG_score", tips_only=True)
scf.tl.pseudotime(lin, n_jobs=2, n_map=1, seed=42)
print(f"scFates done {time.time()-t0:.0f}s | tips: {list(lin.uns['graph']['tips'])}")
print("segments x cell type:\n", pd.crosstab(lin.obs["cell_type"], lin.obs["seg"]))

keys = ["t", "palantir_pseudotime", "dpt_pseudotime"]
agree = pd.DataFrame([[spearmanr(lin.obs[a], lin.obs[b]).statistic for b in keys] for a in keys], index=keys, columns=keys)
print("\nmethod agreement (Spearman, all lineage cells):\n", agree.round(3))
print("\nmedian pseudotime by cell type:\n", lin.obs.groupby("cell_type", observed=True)[keys].median().round(3))

# ---- Step 4: per-sample summary of RG pseudotime (Fig. 1j analogue), then tests across animals ----
rg = lin.obs[rg_mask].copy()
rows = []
for key in keys:
    ps = rg.groupby("sample_id", observed=True).agg(median_pt=(key, "median"), mean_pt=(key, "mean"),
         genotype=("genotype", "first"), sex=("sex", "first"), run=("multiplex_id", "first"), n_rg=(key, "size"))
    ps["genotype"] = ps["genotype"].astype(str); ps["sex"] = ps["sex"].astype(str); ps["run"] = ps["run"].astype(str)
    ps.to_csv(f"{OUT}/e14_rg_pseudotime_per_sample_{key}.csv")
    ps["g"] = pd.Categorical(ps["genotype"], categories=["WT"] + GENOS)
    ols = smf.ols("median_pt ~ sex + g", data=ps).fit()
    ols_run = smf.ols("median_pt ~ sex + run + g", data=ps).fit()
    wt = ps.loc[ps.genotype == "WT", "median_pt"]
    for g in GENOS:
        x = ps.loc[ps.genotype == g, "median_pt"]
        rows.append({"method": key, "genotype": g, "n": len(x), "median_of_medians": x.median(),
                     "WT_median_of_medians": wt.median(), "diff_vs_WT": x.median() - wt.median(),
                     "p_mannwhitney": mannwhitneyu(x, wt, alternative="two-sided").pvalue,
                     "p_ols_sex": ols.pvalues[f"g[T.{g}]"], "p_ols_sex_run": ols_run.pvalues[f"g[T.{g}]"]})
res = pd.DataFrame(rows)
for m, sub in res.groupby("method"):
    for c in ["p_mannwhitney", "p_ols_sex"]:
        res.loc[sub.index, c + "_BH"] = multipletests(sub[c], method="fdr_bh")[1]
res.to_csv(f"{OUT}/e14_rg_pseudotime_tests.csv", index=False)

# pooled mutants vs WT on per-sample medians (scFates t)
ps = pd.read_csv(f"{OUT}/e14_rg_pseudotime_per_sample_t.csv", index_col=0)
ps["mutant"] = (ps.genotype != "WT").astype(int)
pooled = smf.ols("median_pt ~ sex + mutant", data=ps).fit()
print("\npooled mutants vs WT (per-sample medians, scFates t): coef %.4f, p %.4g" % (pooled.params["mutant"], pooled.pvalues["mutant"]),
      "| Mann-Whitney p %.4g" % mannwhitneyu(ps.loc[ps.mutant == 1, "median_pt"], ps.loc[ps.mutant == 0, "median_pt"]).pvalue)

# compare genotype ordering with the paper's Fig. 1j (closest to WT first)
paper_order = ["Ash1l+/-", "Ptchd1-/y", "Bckdk-/-", "Usp7+/-", "Wac+/-", "Trip12+/-", "Cul3+/-", "Kdm6b+/-",
               "Kmt5b+/-", "Setd5+/-", "Hnrnpu+/-"]
for key in keys:
    r = res[res.method == key].set_index("genotype")
    ours = r.loc[paper_order, "median_of_medians"]
    rho = spearmanr(ours.values, -np.arange(11)).statistic
    below = int((r["median_of_medians"] < r["WT_median_of_medians"]).sum())
    print(f"{key:20s} genotypes below WT: {below}/11 | Spearman with paper's order: {rho:.2f}")
print("\n", res[res.method == "t"].drop(columns="method").round(4).sort_values("median_of_medians").to_string(index=False))

# ---- bimodality: early (RG1-like) vs late (RG2-like) mode, and its relation to cell-cycle phase ----
v = rg["t"].to_numpy()
hist, edges = np.histogram(v, bins=60)
centers = (edges[:-1] + edges[1:]) / 2
sm = np.convolve(hist, np.ones(5) / 5, mode="same")
peaks = [i for i in range(2, len(sm) - 2) if sm[i] == sm[i - 2:i + 3].max() and sm[i] > 0.1 * sm.max()]
print("\nRG pseudotime density peaks at:", np.round(centers[peaks], 3))
if len(peaks) >= 2:
    lo, hi = peaks[0], peaks[1]
    valley = centers[lo + int(np.argmin(sm[lo:hi + 1]))]
    rg["mode"] = np.where(rg["t"] < valley, "early (RG1-like)", "late (RG2-like)")
    print("valley at", round(valley, 3))
    print("phase by mode (row %):\n", (100 * pd.crosstab(rg["mode"], rg["phase"], normalize="index")).round(1))
    frac = rg.groupby("sample_id", observed=True).apply(lambda d: (d["mode"] == "early (RG1-like)").mean()).rename("frac_early")
    fr = frac.to_frame().join(rg.groupby("sample_id", observed=True)["genotype"].first().astype(str))
    fr.to_csv(f"{OUT}/e14_rg_early_mode_fraction_per_sample.csv")
    print("fraction of RG in early mode, median per genotype:\n", fr.groupby("genotype")["frac_early"].median().round(3).sort_values().to_string())
    lin.obs["rg_mode"] = rg["mode"].reindex(lin.obs_names)
    lin.uns["rg_valley"] = float(valley)

lin.obs[["sample_id", "genotype", "sex", "multiplex_id", "cell_type", "phase", "RG_score", "IP_score", "Neuron_score",
         "t", "seg", "palantir_pseudotime", "palantir_entropy", "dpt_pseudotime"]].to_csv(CELLS_PT)
lin.write_h5ad(LINEAGE_PT)
print("saved")
