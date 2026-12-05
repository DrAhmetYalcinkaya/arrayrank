#' Detect hits above a percentile of the controls
#'
#' A sample is a hit for an analyte when its value is above the `q` quantile
#' of that analyte's controls. By default this is the only rule; `min_fold`
#' and `min_diff` add optional margins above the threshold.
#'
#' Each control is also scored leave-one-out against the other controls,
#' which estimates the method's own false-positive rate (`control_hits`,
#' and `attr(, "control_fp_rate")` overall).
#'
#' With few controls, a 95th percentile is close to the control maximum. The
#' result reports `n_controls` per analyte and warns below 10.
#'
#' After [denoise()], many control values are 0, so the threshold can be 0
#' and any positive value counts; add `min_diff` in that case.
#'
#' Analytes are ranked by number of hits, then the median ratio of value to
#' threshold among hits.
#'
#' @inheritParams detect.hits
#' @param q Control quantile (default 0.95).
#' @param quantile_type Passed to [stats::quantile()] (`type`).
#' @param min_fold,min_diff Optional extra rules: value / threshold and
#'   value - threshold must reach these. Off (`NULL`) by default.
#' @param loo Score controls leave-one-out.
#' @param pseudo Lower limit for the threshold in ratios, so a threshold of 0
#'   (common after [denoise()]) does not give infinite ratios.
#' @return A ranked data frame like [detect.hits()], with `threshold`,
#'   `n_controls`, `control_hits`, `median_ratio`, and the chance level:
#'   `n_examined`, `expected_by_chance` (`n_examined x (1 - q)`, the number
#'   of hits expected if the examined samples looked like the controls) and
#'   `p_chance` (binomial probability of at least `n_hits` hits by chance; not
#'   corrected for testing many analytes, and conservative when `min_fold` or
#'   `min_diff` is set). The ranking does not use them. Here `max_fold` and
#'   `max_diff` are measured against the threshold, not the control mean.
#' @export
#' @examples
#' set.seed(1)
#' m <- matrix(rlnorm(300, 5), 20, dimnames = list(paste0("P", 1:20), paste0("S", 1:15)))
#' m["P1", 14:15] <- 1e4
#' x <- as_arrayset(m, groups = rep(c("ctrl", "case"), c(12, 3)))
#' quant.hits(x, controls = "ctrl")
quant.hits <- function(x, controls, examine = NULL, layer = NULL, q = 0.95, quantile_type = 7,
                       min_fold = NULL, min_diff = NULL, loo = TRUE, min_hits = 1, pseudo = 1,
                       denoise = NULL, denoise_args = list(),
                       analyte_types = c("analyte", "control", "reference"), hits_only = TRUE,
                       values = FALSE, group_by = "group", sample_col = NULL, group_col = NULL, ...) {
  inp <- .hit_input(x, layer, controls, examine, denoise, denoise_args, analyte_types,
                    sample_col, group_col, group_by = group_by, ...)
  m <- inp$m
  cm <- m[, inp$ci, drop = FALSE]
  em <- m[, inp$ei, drop = FALSE]
  qf <- function(v) {
    v <- v[!is.na(v)]
    if (!length(v)) NA_real_ else stats::quantile(v, probs = q, type = quantile_type, names = FALSE)
  }
  thr <- apply(cm, 1, qf)
  nc <- rowSums(!is.na(cm))
  few <- nc > 0 & nc < 10
  if (any(few)) warning("Fewer than 10 controls for ", sum(few), " analyte(s) (min ", min(nc[few]),
                            "); the ", q, " quantile is then close to the control maximum.", call. = FALSE)
  rule <- function(v, t) {
    h <- v > t
    if (!is.null(min_fold)) h <- h & v / pmax(t, pseudo) >= min_fold
    if (!is.null(min_diff)) h <- h & v - t >= min_diff
    h[is.na(h)] <- FALSE
    h
  }
  hits <- rule(em, thr)
  n <- rowSums(hits)
  n[n < min_hits] <- 0L
  hits[n == 0, ] <- FALSE

  ch <- matrix(FALSE, nrow(m), ncol(cm))
  if (loo && ncol(cm) > 1) {
    for (j in seq_len(ncol(cm))) ch[, j] <- rule(cm[, j], apply(cm[, -j, drop = FALSE], 1, qf))
  }
  ratio <- em / pmax(thr, pseudo)
  s <- data.frame(analyte = rownames(m), n_hits = n, hit_samples = .hit_samples(hits, colnames(em)),
                  max_fold = .row_max_hits(ratio, hits), max_diff = .row_max_hits(em - thr, hits),
                  median_ratio = .hit_median(ratio, hits), threshold = thr, n_controls = nc,
                  control_hits = rowSums(ch), stringsAsFactors = FALSE)
  # chance level: each examined value has a (1 - q) chance of exceeding the
  # control q quantile when it comes from the control distribution
  ne <- rowSums(!is.na(em))
  s$n_examined <- ne
  s$expected_by_chance <- round(ne * (1 - q), 2)
  s$p_chance <- ifelse(n > 0, stats::pbinom(n - 1, ne, 1 - q, lower.tail = FALSE), 1)
  fp <- if (loo && ncol(cm) > 1) mean(ch[!is.na(cm)]) else NA_real_
  if (!is.na(fp)) message("Leave-one-out control hit rate: ", round(100 * fp, 2), "% per control value.")
  .finish_hits(inp, s, hits, list(s$n_hits, s$median_ratio), hits_only,
               list(control_fp_rate = fp, control_hits = ch,
                    params = list(q = q, quantile_type = quantile_type, min_fold = min_fold, min_diff = min_diff)), values = values)
}
