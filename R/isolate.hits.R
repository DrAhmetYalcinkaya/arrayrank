#' Detect hits with an isolation-forest anomaly pipeline
#'
#' For each analyte, an isolation forest scores how anomalous each sample is.
#' The score is weighted by a sigmoid of the value, so only high anomalies
#' count. Samples whose weighted score reaches `anomaly_scale` set an
#' intensity cut-off; a sample is a hit when it is at or above that cut-off
#' and at least `fold_threshold` times the baseline (median of the controls,
#' or of the examined samples when there are no controls).
#'
#' Each hit scores `log10(value) x log2(fold) x weighted score`. An analyte's
#' score is the sum over examined hits plus `penalize` times the sum over
#' control hits, and the rank uses that score times the number of hits.
#'
#' Changes from earlier releases: results are reproducible (`seed`), the
#' sigmoid slope adapts to each analyte's spread (`sigmoid_scale / MAD`, so
#' MFI, log and normalized data behave alike), logs and folds use a
#' pseudo-count, `examine = NULL` really leaves controls out, and the fast
#' and detailed modes share one calculation.
#'
#' Needs the \pkg{isotree} package.
#'
#' @inheritParams detect.hits
#' @param controls Control group label(s), or `NULL` to run without controls.
#' @param mad_multiplier Sigmoid midpoint = median + `mad_multiplier` x MAD.
#' @param sigmoid_scale Slope of the sigmoid in MAD units (default 1).
#' @param sigmoid_k Fixed slope instead (the old default was 0.0005).
#' @param anomaly_scale Weighted-score threshold for anomalies.
#' @param fold_threshold Minimum fold over the baseline.
#' @param ntrees Number of trees.
#' @param penalize Multiplier for control hits: 0 ignores them, negative
#'   values lower the analyte's score.
#' @param seed Random seed; results are identical for the same seed.
#' @param log_fit Fit the forest on `log10(value)`, which suits right-skewed
#'   signals.
#' @param pseudo Pseudo-count for the baseline and logs.
#' @param min_n Skip analytes with fewer non-missing values.
#' @param cores Run analytes in parallel with this many cores (not on
#'   Windows).
#' @param detailed Also return per-sample results for every analyte.
#' @return A ranked data frame like [detect.hits()] with `score`,
#'   `rank_score`, `control_hits`, `cutoff` and `baseline`. With
#'   `detailed = TRUE`, a list with `summary` and `details` (one data frame
#'   per analyte).
#' @export
isolate.hits <- function(x, controls = NULL, examine = NULL, layer = NULL,
                         mad_multiplier = 2, sigmoid_scale = 1, sigmoid_k = NULL,
                         anomaly_scale = 0.6, fold_threshold = 10, ntrees = 200,
                         penalize = 0, seed = 1, log_fit = FALSE, pseudo = 1, min_n = 5,
                         cores = 1, detailed = FALSE, denoise = NULL, denoise_args = list(),
                         analyte_types = c("analyte", "control", "reference"), hits_only = TRUE,
                         values = FALSE, group_by = "group", sample_col = NULL, group_col = NULL, ...) {
  if (!requireNamespace("isotree", quietly = TRUE)) {
    stop("isolate.hits() needs the 'isotree' package: install.packages(\"isotree\")", call. = FALSE)
  }
  inp <- .hit_input(x, layer, controls, examine, denoise, denoise_args, analyte_types,
                    sample_col, group_col, need_controls = FALSE, group_by = group_by, ...)
  if (is.null(controls)) {
    message("No controls: the baseline is the median of the examined samples and penalize is ignored.")
    penalize <- 0
  }
  m <- inp$m
  cols <- c(inp$ei, inp$ci)
  am <- m[, cols, drop = FALSE]
  is_ctrl <- c(rep(FALSE, length(inp$ei)), rep(TRUE, length(inp$ci)))
  base_cols <- if (length(inp$ci)) is_ctrl else !is_ctrl

  one <- function(i) {
    v <- am[i, ]
    ok <- !is.na(v)
    res <- list(score = rep(NA_real_, length(v)), sig = rep(NA_real_, length(v)), hit = rep(FALSE, length(v)),
                fold = rep(NA_real_, length(v)), value = rep(NA_real_, length(v)), baseline = NA_real_, cutoff = NA_real_)
    if (sum(ok) < min_n || stats::sd(v[ok]) == 0) return(res)
    fitv <- if (log_fit) log10(pmax(v[ok], pseudo)) else v[ok]
    iso <- isotree::isolation.forest(data.frame(value = fitv), sample_size = sum(ok), ntrees = ntrees,
                                     seed = seed, nthreads = 1)
    sc <- rep(NA_real_, length(v))
    sc[ok] <- stats::predict(iso, data.frame(value = fitv), type = "score")
    med <- stats::median(v, na.rm = TRUE)
    md <- stats::mad(v, na.rm = TRUE)
    k <- sigmoid_k %||% (sigmoid_scale / max(md, pseudo))
    sig <- 1 / (1 + exp(-k * (v - (med + mad_multiplier * md))))
    comp <- sc * sig
    base <- max(stats::median(v[base_cols], na.rm = TRUE), pseudo)
    fold <- v / base
    anom <- !is.na(comp) & comp >= anomaly_scale
    hit <- rep(FALSE, length(v))
    cut <- NA_real_
    if (any(anom)) {
      cut <- min(v[anom])
      hit <- !is.na(v) & v >= cut & fold >= fold_threshold
    }
    val <- ifelse(hit, log10(pmax(v, pseudo)) * log2(pmax(fold, 1)) * comp, NA_real_)
    list(score = comp, sig = sig, iso = sc, hit = hit, fold = fold, value = val, baseline = base, cutoff = cut)
  }
  idx <- seq_len(nrow(am))
  res <- if (cores > 1 && .Platform$OS.type != "windows") parallel::mclapply(idx, one, mc.cores = cores) else lapply(idx, one)

  hit_all <- do.call(rbind, lapply(res, `[[`, "hit"))
  fold_all <- do.call(rbind, lapply(res, `[[`, "fold"))
  val_all <- do.call(rbind, lapply(res, `[[`, "value"))
  dimnames(hit_all) <- dimnames(fold_all) <- dimnames(val_all) <- dimnames(am)
  ex <- !is_ctrl
  hits <- hit_all[, ex, drop = FALSE]
  chits <- hit_all[, is_ctrl, drop = FALSE]
  target <- rowSums(ifelse(hits, val_all[, ex, drop = FALSE], 0), na.rm = TRUE)
  penalty <- penalize * rowSums(ifelse(chits, val_all[, is_ctrl, drop = FALSE], 0), na.rm = TRUE)
  n <- rowSums(hits)
  score <- target + penalty
  base <- vapply(res, `[[`, 0, "baseline")
  diff <- am[, ex, drop = FALSE] - base
  s <- data.frame(analyte = rownames(am), n_hits = n, hit_samples = .hit_samples(hits, colnames(am)[ex]),
                  max_fold = .row_max_hits(fold_all[, ex, drop = FALSE], hits),
                  max_diff = .row_max_hits(diff, hits),
                  median_fold = .hit_median(fold_all[, ex, drop = FALSE], hits),
                  score = score, rank_score = score * n, control_hits = rowSums(chits),
                  cutoff = vapply(res, `[[`, 0, "cutoff"), baseline = base, stringsAsFactors = FALSE)
  out <- .finish_hits(inp, s, hits, list(as.numeric(s$n_hits > 0), s$rank_score), hits_only,
                      list(control_hits = chits,
                           params = list(seed = seed, anomaly_scale = anomaly_scale, fold_threshold = fold_threshold,
                                         sigmoid_scale = sigmoid_scale, sigmoid_k = sigmoid_k, penalize = penalize)), values = values)
  if (!detailed) return(out)
  smp <- inp$x$samples[cols, c("sample_id", "group"), drop = FALSE]
  details <- lapply(seq_along(res), function(i) {
    r <- res[[i]]
    data.frame(smp, control = is_ctrl, value = am[i, ], if_score = r$iso %||% NA_real_, sigmoid = r$sig,
               weighted_score = r$score, fold = r$fold, hit = r$hit, hit_value = r$value,
               row.names = NULL, stringsAsFactors = FALSE)
  })
  names(details) <- rownames(am)
  list(summary = out, details = details)
}
