"""Stage A: RG-lineage subset -> normalize, HVG, PCA, Harmony (by sequencing run), scores, cell cycle, PAGA.
Follows single-cell-atlas-workflow (steps 5-6, 9) and single-cell-pseudotime (step 1)."""
import numpy as np, pandas as pd, scanpy as sc, anndata as ad, harmonypy
from config import E14_H5AD, LINEAGE_PREP

LIN = ["RG", "int Progenitors", "SVZ (migrating)", "Cortical Plate"]        # same cells as the paper's trajectory
a = ad.read_h5ad(E14_H5AD)
lin = a[a.obs["final_annotation"].isin(LIN)].copy()
del a
lin.obs["cell_type"] = pd.Categorical(lin.obs["final_annotation"].astype(str), categories=LIN)
del lin.layers["counts"]                                       # X holds the raw counts already
lin.layers["counts"] = lin.X.copy()
print(lin)

sc.pp.normalize_total(lin, target_sum=1e4)
sc.pp.log1p(lin)
sc.pp.highly_variable_genes(lin, n_top_genes=3000, flavor="seurat_v3", layer="counts", batch_key="multiplex_id")
sc.pp.pca(lin, n_comps=50, mask_var="highly_variable")

ho = harmonypy.run_harmony(lin.obsm["X_pca"], lin.obs, "multiplex_id", random_state=0)
Z = np.asarray(ho.Z_corr)
lin.obsm["X_pca_harmony"] = Z if Z.shape[0] == lin.n_obs else Z.T

markers = {"RG": ["Pax6", "Sox2", "Hes5", "Fabp7", "Slc1a3", "Vim"],
           "IP": ["Eomes", "Neurog2", "Btg2", "Neurod1"],
           "Neuron": ["Neurod2", "Tbr1", "Bcl11b", "Satb2", "Neurod6", "Mef2c"]}
for k, g in markers.items():
    sc.tl.score_genes(lin, [x for x in g if x in lin.var_names], score_name=f"{k}_score", random_state=0)
s_genes = ["MCM5","PCNA","TYMS","FEN1","MCM2","MCM4","RRM1","UNG","GINS2","MCM6","CDCA7","DTL","PRIM1","UHRF1",
           "HELLS","RFC2","RPA2","NASP","RAD51AP1","GMNN","WDR76","SLBP","CCNE2","UBR7","POLD3","MSH2","ATAD2",
           "RAD51","RRM2","CDC45","CDC6","EXO1","TIPIN","DSCC1","BLM","CASP8AP2","USP1","CLSPN","POLA1","CHAF1B","BRIP1","E2F8"]
g2m_genes = ["HMGB2","CDK1","NUSAP1","UBE2C","BIRC5","TPX2","TOP2A","NDC80","CKS2","NUF2","CKS1B","MKI67","TMPO",
             "CENPF","TACC3","SMC4","CCNB2","CKAP2L","CKAP2","AURKB","BUB1","KIF11","ANP32E","TUBB4B","GTSE1","KIF20B",
             "HJURP","CDCA3","CDC20","TTK","CDC25C","KIF2C","RANGAP1","NCAPD2","DLGAP5","CDCA2","CDCA8","ECT2","KIF23",
             "HMMR","AURKA","PSRC1","ANLN","LBR","CKAP5","CENPE","CTCF","NEK2","G2E3","GAS2L3","CBX5","CENPA"]
cap = lambda L: [g.capitalize() for g in L if g.capitalize() in lin.var_names]
sc.tl.score_genes_cell_cycle(lin, s_genes=cap(s_genes), g2m_genes=cap(g2m_genes), random_state=0)

print("\nmarker scores by author label (sanity check of annotation):\n",
      lin.obs.groupby("cell_type", observed=True)[["RG_score", "IP_score", "Neuron_score"]].mean().round(3))
print("\ncell-cycle phase by author label (row %):\n",
      (100 * pd.crosstab(lin.obs.cell_type, lin.obs.phase, normalize="index")).round(1))

sc.pp.neighbors(lin, use_rep="X_pca_harmony", n_neighbors=30, random_state=0)
sc.tl.paga(lin, groups="cell_type")
print("\nPAGA connectivities:\n", pd.DataFrame(lin.uns["paga"]["connectivities"].toarray(), index=LIN, columns=LIN).round(2))
sc.tl.umap(lin, random_state=0)
lin.write_h5ad(LINEAGE_PREP)
print("saved")
