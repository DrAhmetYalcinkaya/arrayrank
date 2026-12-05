# Example pipeline for arrayrank 2.0 -----------------------------------------
# Install the redesign branch once:
#   install.packages("remotes")
#   if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install("limma")
#   remotes::install_github("DrAhmetYalcinkaya/arrayrank", ref = "redesign")
#   install.packages("isotree")   # only for isolate.hits()
library(arrayrank)

# Point this at your folder of example files (huprot/, chambered_covr/,
# luminex/, keys/).
ex <- "path/to/examples"

# 1. HuProt slides ------------------------------------------------------------
hp <- read_gpr(file.path(ex, "huprot"), layout = "huprot",
               key = file.path(ex, "keys", "Groups_vector_2025_ELLAandAHMET.xlsx"),
               fg = "median", bg = "subtract")
hp                                   # summary: layers, groups, QC tables
qc(hp)$discordant                    # discordant duplicate spots
hp <- correct_low(hp, floor = 10)    # compress (default): -5000 -> ~5, not 490
hp <- qc_reference(hp)               # flags low-IgG slides in qc(hp)$reference
hp <- normalize(hp, method = "quantile")
export_xlsx(hp, "HuProt_complete.xlsx")

# 2. Chambered / segmented slides (21 samples per slide) -----------------------
ch <- read_gpr(file.path(ex, "chambered_covr"), layout = "chambered",
               key = file.path(ex, "keys", "keyfile3_CovR.xlsx"))
ch <- correct_low(ch)
ch <- qc_reference(ch)
low_igg <- qc(ch)$reference$sample_id[qc(ch)$reference$low]
ch <- normalize(ch, method = "quantile", exclude = low_igg)   # or by = "array"

# Data in any shape
get_data(ch)                                        # normalized, analytes x samples
get_data(ch, layer = "raw", samples_as_rows = TRUE) # tidy, one row per block
get_data(ch, layer = c("raw", "normalized"), format = "long")

# Hit detection: pick the grouping column with group_by
h1 <- detect.hits(ch, controls = "HC", group_by = "cohort",
                  fold_threshold = 5, diff_threshold = 2000)
h2 <- detect.hits(ch, controls = "HC", examine = "CovR_flag", group_by = "group",
                  fold_threshold = 5, diff_threshold = 2000)
h3 <- quant.hits(ch, controls = "HC", group_by = "cohort", q = 0.95)
h4 <- quant.hits(ch, controls = "HC", group_by = "cohort", denoise = "control_mean_sd")
h5 <- isolate.hits(ch, controls = "HC", group_by = "cohort", fold_threshold = 5,
                   penalize = -4, seed = 1)
head(h1[, 1:9])
attr(h3, "control_fp_rate")          # leave-one-out false-positive rate

# Built-in blank spots (EMPTY) as per-block noise
ch_dn <- denoise(ch, method = "blank")
quant.hits(ch_dn, controls = "HC", group_by = "cohort")

# 3. Luminex ---------------------------------------------------------------------
# Wide table (already normalized here) or the long instrument export with qc_flag
lx <- read_luminex(file.path(ex, "luminex", "Luminex25_wide_norm.xlsx"))
lx <- normalize(lx, method = "bridge", batch = c("assay", "quadrant"))  # factors ~1 on this file
plot_normalization(lx)
quant.hits(lx, controls = "BD", examine = "APS1")
detect.hits(lx, controls = "BD", examine = "APS1", fold_threshold = 5, diff_threshold = 500,
            denoise = "blank", denoise_args = list(blank_source = "analytes"))

# 4. Any other table -----------------------------------------------------------
# my_df: one row per sample, a Sample and a Group column, numeric analyte columns
# detect.hits(my_df, controls = "HC", sample_col = "Sample", group_col = "Group")
