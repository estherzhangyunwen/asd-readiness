"""Shared paths for the Python (skills) rebuild of Schwarz et al. 2026 Fig. 1 at E14.5.
Run every script from this folder:  python 01_build_adata.py
GEO GSE328363 files live outside the repo; override with  export SCHWARZ_DATA_DIR=/path/to/data"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("SCHWARZ_DATA_DIR", os.path.join(HERE, "../../../../data"))
E14_RDS = os.path.join(DATA_DIR, "GSE328363_cx_e14_diet_seurat_RNA_assay.rds")
WORK = os.path.join(HERE, "work")        # large intermediates, git-ignored
RES = os.path.join(HERE, "results")      # small tables, committed
FIG = os.path.join(HERE, "figures")      # plots, committed
for d in (WORK, RES, FIG):
    os.makedirs(d, exist_ok=True)
E14_EXPORT = os.path.join(WORK, "e14")                   # written by 00_export_seurat.R
E14_H5AD = os.path.join(WORK, "e14.h5ad")
LINEAGE_PREP = os.path.join(WORK, "lineage_prep.h5ad")
LINEAGE_PT = os.path.join(WORK, "lineage_pt.h5ad")
CELLS_PT = os.path.join(WORK, "e14_lineage_cells_pseudotime.csv.gz")
R_REBUILD = os.path.join(HERE, "..", "pseudotime", "results")   # the sibling R rebuild, for 08_compare_with_r.py
