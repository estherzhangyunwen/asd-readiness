"""Stage C: figures mirroring Fig. 1e and 1h-j, from the CSV outputs."""
import numpy as np, pandas as pd, anndata as ad, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns

from config import RES as OUT, FIG, LINEAGE_PT
import os; os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 160})
GENOS = ["Ash1l+/-", "Bckdk-/-", "Cul3+/-", "Hnrnpu+/-", "Kdm6b+/-", "Kmt5b+/-", "Ptchd1-/y",
         "Setd5+/-", "Trip12+/-", "Usp7+/-", "Wac+/-"]
CT = ["Cortical hem", "Cortical Plate", "Ganglionic eminences", "int Progenitors", "Interneurons MGE",
      "Layer I (Cajal-Retzius)", "RG", "SVZ (migrating)", "SVZ (proliferating)"]

# ---------- Fig. 1e analogue: triangle grid ----------
nb = pd.read_csv(f"{OUT}/e14_nbglm_per_genotype.csv").query("model == 'sex'")
pp = pd.read_csv(f"{OUT}/e14_effect_pct_points.csv", index_col=0)
p = nb.pivot(index="genotype", columns="cell_type", values="p").loc[GENOS, CT]
fig, ax = plt.subplots(figsize=(5.6, 4.6))
def col(pv, up):
    if pv >= 0.1: return "white"
    if up: return "#c51b7d" if pv < 0.01 else "#f1b6da"
    return "#2166ac" if pv < 0.01 else "#92c5de"
for i, g in enumerate(GENOS):
    for j, c in enumerate(CT):
        d = pp.loc[g, c]; up = d > 0
        ax.scatter(j, i, marker="^" if up else "v", s=8 + 9 * abs(d) ** 1.5, c=col(p.loc[g, c], up),
                   edgecolors="#555555", linewidths=0.6)
ax.set_xticks(range(len(CT))); ax.set_xticklabels(CT, rotation=40, ha="right")
ax.set_yticks(range(len(GENOS))); ax.set_yticklabels(GENOS, style="italic"); ax.invert_yaxis()
ax.set_xlim(-0.6, len(CT) - 0.4); ax.set_ylim(len(GENOS) - 0.4, -0.6)
for s, lab in [(5, "±5 pp"), (10, "±10 pp"), (15, "±15 pp")]:
    ax.scatter([], [], marker="^", s=8 + 9 * s ** 1.5, c="white", edgecolors="#555555", label=lab)
for cc, lab in [("#c51b7d", "up, P<0.01"), ("#f1b6da", "up, P<0.1"), ("#92c5de", "down, P<0.1"), ("#2166ac", "down, P<0.01")]:
    ax.scatter([], [], marker="s", s=40, c=cc, label=lab)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, labelspacing=1.1)
ax.set_title("E14.5 cell-type abundance vs WT (NB GLM, nominal P)")
fig.tight_layout(); fig.savefig(f"{FIG}/fig1e_triangle_grid.png", bbox_inches="tight"); plt.close(fig)

# ---------- per-sample proportions for the two headline cell types ----------
tab = pd.read_csv(f"{OUT}/e14_counts_per_sample.csv", index_col=0)
meta = tab[["genotype", "sex", "run"]]; counts = tab.drop(columns=["genotype", "sex", "run"])
props = (100 * counts.div(counts.sum(1), axis=0)).join(meta)
order = ["WT"] + GENOS
fig, axs = plt.subplots(1, 2, figsize=(8.5, 3.4), sharey=False)
for ax, c in zip(axs, ["Cortical Plate", "RG"]):
    sns.stripplot(data=props, x="genotype", y=c, order=order, ax=ax, color="black", size=3.5, jitter=0.15)
    sns.pointplot(data=props, x="genotype", y=c, order=order, ax=ax, color="#c51b7d", errorbar=None,
                  linestyle="none", markers="_", markersize=14)
    ax.axhline(props.loc[props.genotype == "WT", c].mean(), ls="--", c="grey", lw=0.8)
    ax.set_ylabel(f"% of nuclei: {c}"); ax.set_xlabel(""); ax.tick_params(axis="x", rotation=60)
fig.suptitle("One dot per animal; dashed line = WT mean", y=1.0)
fig.tight_layout(); fig.savefig(f"{FIG}/per_sample_proportions.png", bbox_inches="tight"); plt.close(fig)

# ---------- Fig. 1h analogue: lineage UMAPs ----------
lin = ad.read_h5ad(LINEAGE_PT, backed="r")
o = lin.obs; um = lin.obsm["X_umap"][:]
fig, axs = plt.subplots(1, 3, figsize=(12, 3.8))
pal = {"RG": "#41b6c4", "int Progenitors": "#a1d99b", "SVZ (migrating)": "#bcbddc", "Cortical Plate": "#2c7fb8"}
rnd = np.random.default_rng(0).permutation(len(o))
axs[0].scatter(um[rnd, 0], um[rnd, 1], s=0.3, c=o["cell_type"].astype(str).map(pal).to_numpy()[rnd], rasterized=True)
for k, v in pal.items(): axs[0].scatter([], [], c=v, s=20, label=k)
axs[0].legend(frameon=False, markerscale=1, fontsize=8, loc="lower left"); axs[0].set_title("Authors' labels")
sca = axs[1].scatter(um[rnd, 0], um[rnd, 1], s=0.3, c=o["t"].to_numpy()[rnd], cmap="viridis", rasterized=True)
plt.colorbar(sca, ax=axs[1], fraction=0.04); axs[1].set_title("scFates pseudotime (root = RG)")
ph = {"G1": "#1f77b4", "S": "#2ca02c", "G2M": "#ff7f0e"}
axs[2].scatter(um[rnd, 0], um[rnd, 1], s=0.3, c=o["phase"].astype(str).map(ph).to_numpy()[rnd], rasterized=True)
for k, v in ph.items(): axs[2].scatter([], [], c=v, s=20, label=k)
axs[2].legend(frameon=False, fontsize=8, loc="lower left"); axs[2].set_title("Cell-cycle phase")
for ax in axs: ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
fig.tight_layout(); fig.savefig(f"{FIG}/fig1h_lineage_umaps.png", bbox_inches="tight"); plt.close(fig)

# ---------- Fig. 1i analogue: RG pseudotime density per genotype ----------
rg = o[o["cell_type"] == "RG"][["t", "genotype", "phase", "sample_id"]].copy()
rg["genotype"] = rg["genotype"].astype(str)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
gpal = dict(zip(GENOS, sns.color_palette("tab20", 11)))
for g in GENOS:
    sns.kdeplot(rg.loc[rg.genotype == g, "t"], ax=ax, color=gpal[g], lw=1, label=g)
sns.kdeplot(rg.loc[rg.genotype == "WT", "t"], ax=ax, color="black", lw=2.2, label="WT")
if "rg_valley" in lin.uns: ax.axvline(lin.uns["rg_valley"], c="grey", lw=0.8)
ax.set_xlabel("Pseudotime (RG cells)"); ax.set_ylabel("Density (area 1 per genotype)")
ax.legend(fontsize=6.5, ncol=2, frameon=False)
fig.tight_layout(); fig.savefig(f"{FIG}/fig1i_rg_density.png", bbox_inches="tight"); plt.close(fig)

# ---------- Fig. 1j analogue: per-sample median RG pseudotime ----------
ps = pd.read_csv(f"{OUT}/e14_rg_pseudotime_per_sample_t.csv", index_col=0)
ordr = ["WT"] + list(ps[ps.genotype != "WT"].groupby("genotype")["median_pt"].median().sort_values(ascending=False).index)
fig, ax = plt.subplots(figsize=(4.4, 4.2))
sns.boxplot(data=ps, y="genotype", x="median_pt", order=ordr, ax=ax, color="lightgray", fliersize=0, width=0.6,
            palette={g: ("#555555" if g == "WT" else "lightgray") for g in ordr}, hue="genotype", legend=False)
sns.stripplot(data=ps, y="genotype", x="median_pt", order=ordr, ax=ax, color="black", size=3.2, jitter=0.12)
ax.axvline(ps.loc[ps.genotype == "WT", "median_pt"].median(), ls="--", c="grey", lw=0.9)
ax.set_xlabel("Median pseudotime of RG (per animal)"); ax.set_ylabel("")
fig.tight_layout(); fig.savefig(f"{FIG}/fig1j_rg_median_per_sample.png", bbox_inches="tight"); plt.close(fig)
print("figures written:", sorted(os.listdir(FIG)))

# ---------- per-animal share of RG dividing (method-independent) ----------
cy = pd.read_csv(f"{OUT}/e14_rg_cycling_per_sample.csv", index_col=0)
cy["pct"] = 100 * cy["frac_cycling"]
ordr = ["WT"] + list(cy[cy.genotype != "WT"].groupby("genotype")["pct"].median().sort_values().index)
fig, ax = plt.subplots(figsize=(4.4, 4.2))
sns.boxplot(data=cy, y="genotype", x="pct", order=ordr, ax=ax, fliersize=0, width=0.6, hue="genotype", legend=False,
            palette={g: ("#555555" if g == "WT" else "lightgray") for g in ordr})
sns.stripplot(data=cy, y="genotype", x="pct", order=ordr, ax=ax, color="black", size=3.2, jitter=0.12)
ax.axvline(cy.loc[cy.genotype == "WT", "pct"].median(), ls="--", c="grey", lw=0.9)
ax.set_xlabel("% of RG in S or G2M (per animal)"); ax.set_ylabel("")
fig.tight_layout(); fig.savefig(f"{FIG}/rg_percent_dividing_per_sample.png", bbox_inches="tight"); plt.close(fig)
print("cycling figure written")
