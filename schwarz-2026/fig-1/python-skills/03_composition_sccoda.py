"""Shared-control check, per-genotype RG / cortical plate table, and scCODA (skill: single-cell-condition-comparison)."""
import numpy as np, pandas as pd, anndata as ad, time
from config import RES as OUT, E14_H5AD
tab = pd.read_csv(f"{OUT}/e14_counts_per_sample.csv", index_col=0)
meta = tab[["genotype", "sex", "run"]]
counts = tab.drop(columns=["genotype", "sex", "run"])
props = counts.div(counts.sum(1), axis=0)
FIG1E = ["Cortical hem", "Cortical Plate", "Ganglionic eminences", "int Progenitors", "Interneurons MGE",
         "Layer I (Cajal-Retzius)", "RG", "SVZ (migrating)", "SVZ (proliferating)"]
mean_prop = props.join(meta[["genotype"]]).groupby("genotype").mean()[FIG1E]

# --- how much sign agreement does a shared control produce by itself? ---
# Use each MUTANT genotype as a pseudo-control and count agreement among the other 10 mutants (WT excluded).
mut = [g for g in mean_prop.index if g != "WT"]
rows = []
for ct in FIG1E:
    agree = []
    for ctrl in mut:
        others = [g for g in mut if g != ctrl]
        s = np.sign(mean_prop.loc[others, ct] - mean_prop.loc[ctrl, ct])
        agree.append(max((s > 0).sum(), (s < 0).sum()))
    real = np.sign(mean_prop.loc[mut, ct] - mean_prop.loc["WT", ct])
    rows.append({"cell_type": ct, "WT_agreement_of_11": max((real > 0).sum(), (real < 0).sum()),
                 "pseudo_control_median_agreement_of_10": np.median(agree),
                 "pseudo_controls_with_10_of_10": int(sum(a == 10 for a in agree)),
                 "WT_rank_among_12_genotypes": int(mean_prop[ct].rank(ascending=False)["WT"])})
sc_df = pd.DataFrame(rows)
sc_df.to_csv(f"{OUT}/e14_shared_control_check.csv", index=False)
print(sc_df.to_string(index=False))

# --- per-genotype table for the two headline cell types ---
nb = pd.read_csv(f"{OUT}/e14_nbglm_per_genotype.csv")
pp = pd.read_csv(f"{OUT}/e14_effect_pct_points.csv", index_col=0)
rel = pd.read_csv(f"{OUT}/e14_effect_relative_pct.csv", index_col=0)
for ct in ["Cortical Plate", "RG"]:
    t = nb[(nb.cell_type == ct)].pivot(index="genotype", columns="model", values="p")
    t.columns = [f"p_{c}" for c in t.columns]
    t["p_adj_BH(sex)"] = nb[(nb.cell_type == ct) & (nb.model == "sex")].set_index("genotype")["p_adj_BH"]
    t["pct_point_diff"] = pp[ct]; t["relative_pct_diff"] = rel[ct]
    print(f"\n== {ct}\n", t.round(4).sort_values("p_sex").to_string())

# --- scCODA: pooled mutants vs WT (as in the paper's Extended Data scCODA), then per genotype ---
import pertpy as pt
a = ad.read_h5ad(E14_H5AD, backed="r")
obs = a.obs[["sample_id", "genotype", "sex", "final_annotation"]].copy()
obs = obs[obs["final_annotation"].isin(FIG1E)].copy()
obs["final_annotation"] = obs["final_annotation"].astype(str)
obs["group"] = np.where(obs["genotype"].astype(str) == "WT", "WT", "Mutant")
obs["genotype"] = obs["genotype"].astype(str)
cells = ad.AnnData(obs=obs.reset_index(drop=True).astype({"sample_id": str}))
cells.obs_names = cells.obs_names.astype(str)
results = {}
for label, formula in [("pooled", "sex + C(group, Treatment('WT'))"),
                       ("per_genotype", "sex + C(genotype, Treatment('WT'))")]:
    t0 = time.time()
    sccoda = pt.tl.Sccoda()
    md = sccoda.load(cells, type="cell_level", generate_sample_level=True, cell_type_identifier="final_annotation",
                     sample_identifier="sample_id", covariate_obs=["genotype", "group", "sex"])
    md = sccoda.prepare(md, modality_key="coda", formula=formula, reference_cell_type="automatic")
    sccoda.run_nuts(md, modality_key="coda", num_samples=10000, num_warmup=1000, rng_key=1)
    sccoda.set_fdr(md, est_fdr=0.1, modality_key="coda")
    eff = sccoda.get_effect_df(md, modality_key="coda")
    eff.to_csv(f"{OUT}/e14_sccoda_{label}.csv")
    cred = sccoda.credible_effects(md, modality_key="coda")
    hits = cred[cred].reset_index()
    print(f"\nscCODA {label} ({time.time()-t0:.0f}s), reference = {md['coda'].uns['scCODA_params']['reference_cell_type'] if 'scCODA_params' in md['coda'].uns else '?'}")
    print("credible effects at FDR 0.1:\n", hits.iloc[:, :2].to_string(index=False) if len(hits) else "none")
    results[label] = eff
print("\npooled log2FC:\n", results["pooled"].xs("C(group, Treatment('WT'))[T.Mutant]", level=0)["log2-fold change"].round(3).to_string())
