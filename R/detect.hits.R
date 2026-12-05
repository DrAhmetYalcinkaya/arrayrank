#' Detect hits by fold and difference over controls
#'
#' For each analyte, a control reference is taken (`control_stat`) and each
#' examined sample is a hit when both
#' `value / reference >= fold_threshold` and
#' `value - reference >= diff_threshold`.
#'
#' Analytes are ranked by number of hits, then the median fold among hits,
#' then the median difference among hits. Nothing else enters the rank.
#'
#' @param x An arrayset, or a wide or long data frame (see [as_arrayset()]).
#' @param controls Control group label(s).
#' @param examine Group(s) to examine. `NULL`: every non-control group of
#'   real samples (blanks and bridge samples are left out).
#' @param layer Layer to use; default the last one.
#' @param fold_threshold Minimum fold over the control reference.
#' @param diff_threshold Minimum difference from the control reference, in
#'   data units (replaces the old raw `absolute_threshold`).
#' @param control_stat `"median"` (default), `"mean"`, `"trimmed"` (10%
#'   trimmed mean) or `"mean_drop_max"` (mean without the single highest
#'   control, the old rule). Both fold and difference use this reference.
#' @param pseudo Lower limit for the reference when computing folds, so
#'   near-zero controls do not give infinite folds.
#' @param min_hits Report analytes with at least this many hits.
#' @param sdmean,min_mean Optional pre-filters from earlier releases (off by
#'   default): keep analytes whose examined SD/mean exceeds `sdmean`, and
#'   whose examined mean exceeds `min_mean`.
#' @param denoise Optional [denoise()] method run on `layer` first, with
#'   `denoise_args`.
#' @param denoise_args List of further [denoise()] arguments.
#' @param analyte_types Analyte types to test (default: all but blanks).
#' @param hits_only Return only analytes with `>= min_hits` hits.
#' @param values Append each sample's value (examined first, then controls)
#'   as columns. Off by default: the `analyte` column matches
#'   `get_data(x)$analyte` and `x$analytes$analyte_id`, and the hit matrix is
#'   in `attr(, "hits")`, so values can be joined when needed.
#' @param group_by Sample column that defines the groups for `controls` and
#'   `examine` (default `"group"`). Any key column works, e.g. `"cohort"`,
#'   so the same data can be tested by cohort first and then by subgroup.
#' @param sample_col,group_col,... Passed to [as_arrayset()] for data frames.
#' @return A ranked data frame: `analyte`, `n_hits`, `hit_samples`,
#'   `max_fold`, `max_diff`, `median_fold`, `median_diff`, `reference`,
#'   `rank` (plus sample values with `values = TRUE`). The logical hit matrix
#'   (analytes x examined and control samples) is in `attr(, "hits")`, the
#'   samples used in `attr(, "samples")` and the layer in `attr(, "layer")`.
#'   Per-sample folds and differences are in `attr(, "fold")` and
#'   `attr(, "diff")` (analytes x examined samples).
#' @export
#' @examples
#' set.seed(1)
#' m <- matrix(rlnorm(200, 5), 20, dimnames = list(paste0("P", 1:20), paste0("S", 1:10)))
#' m["P1", 9:10] <- 1e5
#' x <- as_arrayset(m, groups = rep(c("ctrl", "case"), c(8, 2)))
#' detect.hits(x, controls = "ctrl", diff_threshold = 1000)
detect.hits <- function(x, controls, examine = NULL, layer = NULL,
                        fold_threshold = 10, diff_threshold = 5000,
                        control_stat = c("median", "mean", "trimmed", "mean_drop_max"),
                        pseudo = 1, min_hits = 1, sdmean = NULL, min_mean = NULL,
                        denoise = NULL, denoise_args = list(),
                        analyte_types = c("analyte", "control", "reference"), hits_only = TRUE,
                        values = FALSE, group_by = "group", sample_col = NULL, group_col = NULL, ...) {
  control_stat <- match.arg(control_stat)
  inp <- .hit_input(x, layer, controls, examine, denoise, denoise_args, analyte_types,
                    sample_col, group_col, group_by = group_by, ...)
  m <- inp$m
  cm <- m[, inp$ci, drop = FALSE]
  em <- m[, inp$ei, drop = FALSE]
  ref <- switch(control_stat,
    mean = rowMeans(cm, na.rm = TRUE),
    median = apply(cm, 1, stats::median, na.rm = TRUE),
    trimmed = apply(cm, 1, mean, trim = 0.1, na.rm = TRUE),
    mean_drop_max = apply(cm, 1, function(v) {
      v <- v[!is.na(v)]
      if (length(v) <= 1) return(if (length(v)) v else NA_real_)
      mean(v[-which.max(v)])
    }))
  fold <- em / pmax(ref, pseudo)
  diff <- em - ref
  hits <- fold >= fold_threshold & diff >= diff_threshold
  hits[is.na(hits)] <- FALSE

  pass <- rep(TRUE, nrow(m))
  if (!is.null(sdmean)) {
    cv <- apply(em, 1, stats::sd, na.rm = TRUE) / rowMeans(em, na.rm = TRUE)
    pass <- pass & !is.na(cv) & cv > sdmean
  }
  if (!is.null(min_mean)) pass <- pass & rowMeans(em, na.rm = TRUE) > min_mean
  hits[!pass, ] <- FALSE
  n <- rowSums(hits)
  n[n < min_hits] <- 0L
  hits[n == 0, ] <- FALSE

  s <- data.frame(analyte = rownames(m), n_hits = n,
                  hit_samples = .hit_samples(hits, colnames(em)),
                  max_fold = .row_max_hits(fold, hits), max_diff = .row_max_hits(diff, hits),
                  median_fold = .hit_median(fold, hits), median_diff = .hit_median(diff, hits),
                  reference = ref, stringsAsFactors = FALSE)
  .finish_hits(inp, s, hits, list(s$n_hits, s$median_fold, s$median_diff), hits_only,
               list(fold = fold, diff = diff, params = list(fold_threshold = fold_threshold, diff_threshold = diff_threshold,
                                  control_stat = control_stat)), values = values)
}
