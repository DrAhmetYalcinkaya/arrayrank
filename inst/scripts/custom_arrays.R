# arrayrank: custom (chambered / segmented) arrays, minimal pipeline ----------
# One sample per block, 21 blocks per slide. Only the necessary steps are run;
# the "# Also:" comments show what else can go at each step.
#
# Install once:
#   install.packages(c("remotes", "ggplot2", "ggrepel"))
#   if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install("limma")
#   remotes::install_github("DrAhmetYalcinkaya/arrayrank", ref = "redesign")
library(arrayrank)
library(ggplot2)

# Settings: change these ----------------------------------------------------
gpr_dir  <- "path/to/gpr_folder"              # folder with the .gpr files
key_file <- "path/to/keyfile.xlsx"            # Array/Block -> sample, group...
out_dir  <- "arrayrank_output"
group_by <- "cohort"                          # key column that defines groups
controls <- "HC"                              # control label in that column
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

# 1. Read ---------------------------------------------------------------------
x <- read_gpr(gpr_dir, layout = "chambered", key = key_file)
x
# Also:
#   fg = "median"                 median instead of mean foreground
#   bg = "none"                   no background subtraction
#   flags = "na"                  drop flagged spots instead of keeping them
#   check_key(key_file)           check the key for duplicates/missing blocks
#   qc(x)$discordant              duplicate spots that disagree
#   qc(x)$saturated, qc(x)$flagged_spots, qc(x)$block_medians

# 2. Correct low values ---------------------------------------------------------
x <- correct_low(x)            # values below 10 compressed, order kept
# Also:
#   correct_low(x, floor = 50)            another floor
#   method = "floor" / "random" / "none"  other ways to handle low values

# 3. Normalize ----------------------------------------------------------------
x <- normalize(x, method = "quantile")
# Also:
#   x <- qc_reference(x)                          flag blocks with low IgG
#   exclude = qc(x)$reference$sample_id[qc(x)$reference$low]
#   by = "array"                                  normalize within each slide
#   method = "median" / "total" / "cyclicloess" / "reference" (IgG spots)
#   scale = "log2" / "zscore" / "robust_z" ...    rescale after normalizing
#   x <- denoise(x, method = "blank")             subtract EMPTY-spot noise
#   x <- denoise(x, method = "control_mean_sd", controls = controls, group_by = group_by)

# 4. Hit detection -------------------------------------------------------------
hits <- detect.hits(x, controls = controls, group_by = group_by,
                    fold_threshold = 5, diff_threshold = 2000)
head(hits[, c("analyte", "n_hits", "median_fold", "median_diff")])
# Also:
#   examine = "CovR"                       test only some groups
#   control_stat = "mean"                  reference other than the median
#   denoise = "control_mean_sd"            noise subtraction inside the call
#   quant.hits(x, controls = controls, group_by = group_by, q = 0.95)
#                                          hit = above the controls' 95th percentile
#   isolate.hits(x, controls = controls, group_by = group_by)
#                                          anomaly-based, works without controls
#   values = TRUE                          add each sample's value to the table

# 5. Output: classic Excel and CSV ---------------------------------------------
export_xlsx(x, file.path(out_dir, "Data_complete.xlsx"))  # Raw, Corrected, Normalized, Samples, Analytes
writexl::write_xlsx(list(Hits = hits), file.path(out_dir, "Hits.xlsx"))
for (l in layers(x)) {
  write.csv(get_data(x, l), file.path(out_dir, paste0(l, ".csv")), row.names = FALSE)
}
write.csv(hits, file.path(out_dir, "hits.csv"), row.names = FALSE)
# Also:
#   export_xlsx(x, file, meta_rows = TRUE)     group/sample rows above the values (old layout)
#   get_data(x, samples_as_rows = TRUE)        one row per sample
#   get_data(x, c("raw", "normalized"), format = "long")
#   attr(hits, "hits")                         TRUE/FALSE matrix, analyte x sample

# 6. Figures -------------------------------------------------------------------
fig <- function(p, name, w = 9, h = 6) ggsave(file.path(out_dir, "figures", name), p, width = w, height = h, dpi = 150)
fig(plot_layers(x, color_by = group_by), "1_layers.png", w = 11, h = 4)
fig(plot_pca(x, color_by = group_by, shape_by = "array"), "2_pca.png", w = 7, h = 5)
fig(plot_groups(x, hits = hits, top = 9), "3_groups.png", w = 10, h = 8)
fig(plot_hits(x, hits, label_by = "sample"), "4_hits.png")
fig(plot_heatmap(x, hits = hits, top = 40), "5_heatmap.png", w = 12, h = 7)
# Also:
#   plot_layers(x, type = "box")               per-block boxplots, to spot weak blocks
#   plot_pca(x, layer = "raw", color_by = "array")   slide effects before normalizing
#   plot_groups(x, analytes = c("IL2", "IFNA2 (S3)"), color_by = "array")
#   plot_heatmap(x, row_scale = "row", cluster_cols = FALSE)  z-scores, key order
#   Each plot is a ggplot: add + theme(...), + labs(...) as usual.
