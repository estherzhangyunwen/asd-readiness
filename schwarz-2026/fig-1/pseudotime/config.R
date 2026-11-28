# Shared settings for the Schwarz et al. 2026 Fig. 1h-j rebuild.
# Run every script from this folder:  Rscript 01_build_trajectory.R

# GEO GSE328363 supplementary files live outside the repo (570 MB).
# Override with:  export SCHWARZ_DATA_DIR=/path/to/data
data_dir <- Sys.getenv("SCHWARZ_DATA_DIR", "../../../../data")
e14_rds  <- file.path(data_dir, "GSE328363_cx_e14_diet_seurat_RNA_assay.rds")

work_dir <- "work"      # large intermediates, git-ignored
res_dir  <- "results"   # small tables, committed
fig_dir  <- "figures"   # plots, committed
for (d in c(work_dir, res_dir, fig_dir)) dir.create(d, showWarnings = FALSE)

seed <- 2026

# RG lineage as drawn in Fig. 1h (labels from the authors' `final_annotation`)
lineage_types <- c("RG", "int Progenitors", "SVZ (migrating)", "Cortical Plate")
lineage_labels <- c("RG" = "RG", "int Progenitors" = "Intermediate progenitors",
                    "SVZ (migrating)" = "SVZ (migrating)", "Cortical Plate" = "Cortical plate")
lineage_cols <- c("RG" = "#1FB5C9", "Intermediate progenitors" = "#9AD48C",
                  "SVZ (migrating)" = "#A9C4E8", "Cortical plate" = "#2166AC")

# Marker sets used for rooting and sanity checks (mouse symbols)
markers <- list(
  progenitor = c("Pax6", "Sox2", "Hes1", "Hes5", "Vim", "Nes", "Fabp7", "Slc1a3"),
  intermediate = c("Eomes", "Neurog2", "Btg2", "Neurod1"),
  neuron = c("Neurod2", "Neurod6", "Tbr1", "Bcl11b", "Mef2c", "Stmn2", "Satb2")
)

# Genotype order and colours, close to Fig. 1i
genotype_levels <- c("WT", "Ash1l+/-", "Bckdk-/-", "Cul3+/-", "Hnrnpu+/-", "Kdm6b+/-",
                     "Kmt5b+/-", "Ptchd1-/y", "Setd5+/-", "Trip12+/-", "Usp7+/-", "Wac+/-")
genotype_cols <- c("WT" = "black", "Ash1l+/-" = "#1B8A8F", "Bckdk-/-" = "#A88A3D",
                   "Cul3+/-" = "#E8706B", "Hnrnpu+/-" = "#B65FA8", "Kdm6b+/-" = "#45C4C9",
                   "Kmt5b+/-" = "#1E7B4A", "Ptchd1-/y" = "#B5BE8C", "Setd5+/-" = "#8CAA2E",
                   "Trip12+/-" = "#F2A93B", "Usp7+/-" = "#8E5BB5", "Wac+/-" = "#3466B0")
