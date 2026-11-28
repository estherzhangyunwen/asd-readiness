import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
from config import E14_EXPORT as d, E14_H5AD
ng, nc = [int(x) for x in open(f"{d}/dim.txt").read().split()]
p = np.fromfile(f"{d}/p.bin", dtype=np.int32)
i = np.fromfile(f"{d}/i.bin", dtype=np.int32)
x = np.fromfile(f"{d}/x.bin", dtype=np.float32)
X = sp.csc_matrix((x, i, p), shape=(ng, nc)).T.tocsr()          # cells x genes
del p, i, x
obs = pd.read_csv(f"{d}/obs.csv", index_col=0, low_memory=False)
bc = open(f"{d}/barcodes.txt").read().split("\n")[:nc]
assert list(obs.index) == bc
genes = open(f"{d}/genes.txt").read().split("\n")[:ng]
umap = pd.read_csv(f"{d}/obsm_umap.csv", index_col=0).loc[bc].to_numpy()
keep = ["sample_id", "sample_name", "multiplex_id", "genotype", "sex", "tissue", "timepoint",
        "nCount_RNA", "nFeature_RNA", "percent.mt", "doublet_class", "wsnn_slm_res.0.5",
        "final_annotation", "final_annotation_merged", "final_annotation_class", "Used_Hash", "InternalMultiplex_Group"]
obs = obs[[c for c in keep if c in obs.columns]].copy()
for c in obs.columns:
    if obs[c].dtype == object:
        obs[c] = obs[c].astype("category")
a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes)))
a.var_names_make_unique()
a.obsm["X_umap_authors"] = umap
a.layers["counts"] = a.X.copy()
a.write_h5ad(E14_H5AD)
print(a)
