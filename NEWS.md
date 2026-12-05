# arrayrank 2.0.0

A redesign around one data object. Old function names are removed (no
aliases); the table below lists what replaces each.

| 1.x | 2.0 |
| --- | --- |
| `read.gpr()` + `extraction()` + `discordant()` | `read_gpr()` (discordant duplicates in `qc(x)$discordant`) |
| `replace.low()` | `correct_low()` |
| `multinorm()` | `normalize()` + `qc_reference()` |
| `assemble.output()` + `store.df()` | the arrayset itself, `get_data()`, `export_xlsx()` |
| `detect.hits()`, `isolate.hits()` | same names, new arguments |
| (none) | `quant.hits()`, `denoise()`, `read_luminex()`, `as_arrayset()`, `check_key()`, `plot_normalization()` |
| (none) | figures: `plot_layers()`, `plot_pca()`, `plot_groups()`, `plot_hits()`, `plot_heatmap()` |

## Figures

* Five ggplot2 figures (ggplot2 is suggested, not required): `plot_layers()`
  (densities, histograms or per-sample boxes for each layer), `plot_pca()`
  (colour/shape by any sample column), `plot_groups()` (values per group with
  hits circled and the hit cut-off drawn), `plot_hits()` (fold over controls
  vs difference, log scales, thresholds, strongest hits labelled) and
  `plot_heatmap()` (clustered or not, split by a sample column, hits dotted).
* Hit results now also carry `attr(, "control_ids")` and `attr(, "group_by")`,
  so plots know the controls and grouping used.
* `inst/scripts/custom_arrays.R`: a minimal chambered/segmented pipeline
  (read, correct, normalize, detect, Excel/CSV, figures) with the options for
  each step as comments. Find it with
  `system.file("scripts", "custom_arrays.R", package = "arrayrank")`.

## Data model

* New `arrayset` object holds `raw`, `corrected`, `normalized` and `denoised`
  layers, a sample table, an analyte table, QC tables and a processing log.
* `get_data()` returns any layer wide (analytes or samples as rows) or long.
  Groups live in the sample table, never in a data row, so the "group labels in
  row 1" layout and the `[-2, ]` row drop are gone.
* `as_arrayset()` builds one from any wide or long data frame; every hit
  function calls it, so plain data frames still work.
* `export_xlsx()` writes the Raw/Corrected/Normalized workbook as an explicit
  step (`meta_rows = TRUE` gives the old layout with metadata rows on top).

## Import

* `read_gpr()` takes a folder or files (the folder picker only opens when
  `path` is missing in an interactive session) and reads GPR files directly,
  locating the header line, so `correctgprstructure.R` is no longer needed and
  `limma::read.maimages()` is no longer used.
* HuProt spots are averaged by clone (`JHU...` prefix); clones sharing a name
  stay separate as `NAME (JHU00260)` instead of `NAME.1`.
* Chambered/segmented arrays: one sample per block, IDs `Arr<digits>Block<NN>`
  as in existing key files. Names printed under 2 to 5 IDs stay separate as
  `NAME (ID)`.
* `flags = "na"` drops GenePix-flagged spots; saturated spots and flag counts
  go to `qc(x)`.
* Each sample's blank-spot level (Buffer/ND or EMPTY, 95th percentile) is
  stored for `denoise(method = "blank")`.
* `check_key()` runs inside the importer: drops unnamed columns and exact
  duplicate rows, pads block numbers, stops on conflicting rows for imported
  samples and warns about missing blocks or samples.
* `read_luminex()` reads the long instrument export or a wide table, makes IDs
  unique as `assay:sample_id`, marks blank and bridge wells, and handles QC
  flags with `flag_action` (`"low_median"` = bead median / 5 by default; `"na"`,
  `"median"`, `"keep"`).

## Processing

* `correct_low()` replaces `replace.low()`. The `"computed"` rule is removed
  (it turned -5000 into 490); the new default `"compress"` keeps values below
  the floor in order between floor/2 and floor. `"floor"`, `"random"` (now
  rank-preserving and seeded) and `"none"` remain.
* `normalize()` separates `method` (none, quantile, median, total, cyclicloess,
  reference, bridge) from `scale` (none, log2, zscore, robust_z, minmax,
  percentile), supports `by =` for within-slide normalization and `exclude =`
  for samples to leave alone. IgG references are only needed for
  `"reference"`/`"bridge"`. The `"arrays"` option is dropped (it was quantile
  normalization again). The old IgG logistic weighting (`"ig"`) is replaced by
  `"reference"`.
* `method = "bridge"` reproduces the Luminex bridging script: per batch
  (e.g. assay x quadrant) factor = overall bridge mean of the reference bead /
  batch mean, capped (default 0.8-1.3).
* `qc_reference()` reports low-IgG samples instead of printing a warning.
* `denoise()` subtracts per-analyte noise (`control_mean_sd`,
  `control_quantile`, `robust`) or built-in blanks (`blank`: blank spots,
  blank beads or blank wells). Every detector takes `denoise =`.

## Hit detection

* All detectors share one interface and output: `analyte`, `n_hits`,
  `hit_samples`, `max_fold`, `max_diff`, method scores and `rank`. Sample
  values are no longer appended (`values = TRUE` brings them back); the
  `analyte` column matches `get_data()` and the logical hit matrix is
  `attr(, "hits")`.
* `group_by =` selects any sample column as the grouping (e.g. `"cohort"`,
  then `"group"`).
* `detect.hits()`: hit = fold over the control reference and difference from
  it (replacing the raw `absolute_threshold`). Ranked only by n_hits, then
  median fold, then median difference. `control_stat` chooses the reference
  (median by default; `mean_drop_max` is the old rule, now without NaN on ties). `sdmean` and
  `min_mean` are optional and off by default.
* New `quant.hits()`: hit = above the `q` quantile of the controls, with
  leave-one-out control false-positive rate, the hits expected by chance
  (`expected_by_chance`, `p_chance`); `min_fold`/`min_diff` optional.
* `isolate.hits()`: `seed` for reproducible results, sigmoid slope scaled to
  each analyte's MAD (`sigmoid_k` keeps a fixed slope), pseudo-counts for logs
  and folds, `examine = NULL` excludes controls, one code path for fast and
  detailed output, optional `cores`. `isotree` moved to Suggests.
