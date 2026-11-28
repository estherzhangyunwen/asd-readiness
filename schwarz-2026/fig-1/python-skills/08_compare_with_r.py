"""Cross-check against the sibling R rebuild (../pseudotime): same animals, same RG counts, and agreement of
per-animal RG pseudotime between R Slingshot and the Python methods."""
import os, pandas as pd
from scipy.stats import spearmanr
from config import RES, R_REBUILD
ra = pd.read_csv(os.path.join(R_REBUILD, "per_animal_rg_pseudotime.tsv"), sep="\t").set_index("sample_id")
py = pd.read_csv(os.path.join(RES, "e14_rg_cycling_per_sample.csv"), index_col=0)
j = ra.join(py, rsuffix="_py", how="inner")
rows = [("animals_in_both", len(j)), ("rg_counts_identical", bool((j.n_rg == j.n_rg_py).all()))]
for k in ["median_t", "median_palantir", "median_dpt", "frac_cycling"]:
    rows.append((f"spearman_R_slingshot_median_vs_py_{k}", round(spearmanr(j.median_pt, j[k]).statistic, 3)))
rows.append(("spearman_R_frac_rg2_vs_py_frac_cycling", round(spearmanr(j.frac_rg2, j.frac_cycling).statistic, 3)))
out = pd.DataFrame(rows, columns=["check", "value"])
out.to_csv(os.path.join(RES, "compare_with_r_rebuild.tsv"), sep="\t", index=False)
print(out.to_string(index=False))
