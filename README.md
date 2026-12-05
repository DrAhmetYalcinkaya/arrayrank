# arrayrank

Finds antibody "hits" in planar protein arrays (GenePix `.gpr`: HuProt and
chambered/segmented arrays), Luminex bead data, or any wide or long table.
Everything is kept in one `arrayset` object with raw, low-corrected,
normalized and denoised layers, and three hit detectors run on it.

## Install

```r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")
install.packages("remotes")
remotes::install_github("DrAhmetYalcinkaya/arrayrank")
install.packages("isotree")   # for isolate.hits()
```

## Workflow

```r
library(arrayrank)

x <- read_gpr("data/chambered", layout = "chambered", key = "key.xlsx")  # or layout = "huprot"
x <- correct_low(x, floor = 10)           # order-preserving low-value correction
x <- qc_reference(x)                       # low-IgG samples -> qc(x)$reference
x <- normalize(x, method = "quantile")     # + scale = "log2", by = "array", ...
export_xlsx(x, "Data_complete.xlsx")

get_data(x)                                # normalized, analytes x samples
get_data(x, layer = "raw", samples_as_rows = TRUE)
get_data(x, layer = c("raw", "normalized"), format = "long")

detect.hits(x, controls = "HC", group_by = "cohort", fold_threshold = 10, diff_threshold = 5000)
quant.hits(x, controls = "HC", q = 0.95, denoise = "control_mean_sd")
isolate.hits(x, controls = "HC", seed = 1)

lx <- read_luminex("luminex_export.csv")   # long export with qc_flag, or wide
lx <- normalize(lx, method = "bridge", batch = c("assay", "quadrant"))
quant.hits(lx, controls = "BD", examine = "APS1")

detect.hits(my_df, controls = "HC", sample_col = "Sample", group_col = "Group")  # any table
```

See `simple_process.R` for a full example, `vignette("arrayrank")` for the
details, and `NEWS.md` for what changed from 1.x.
