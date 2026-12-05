#' Normalize and scale an arrayset
#'
#' Writes the `normalized` layer from `corrected`, or from `raw` if no
#' correction was run. Normalization (across samples) and scaling (a
#' per-analyte transform applied afterwards) are separate arguments, so any
#' pair can be combined.
#'
#' Methods:
#' * `"none"`: no normalization (use with `scale` alone).
#' * `"quantile"`: [limma::normalizeQuantiles()].
#' * `"median"`: each sample scaled so its median equals the median of all
#'   sample medians.
#' * `"total"`: as `"median"` with total signal.
#' * `"cyclicloess"`: [limma::normalizeCyclicLoess()] on `log2(pmax(x, 1))`,
#'   transformed back.
#' * `"reference"`: each sample divided by its mean reference signal relative
#'   to the average over samples. References are IgG spots by default.
#' * `"bridge"`: each batch scaled so that its bridge samples' reference
#'   signal matches the overall bridge mean (see Details).
#'
#' **Bridge normalization** reproduces the Luminex bridging script: for each
#' batch (e.g. assay x quadrant), factor = overall mean of the reference in
#' bridge samples / mean of the reference in that batch's bridge samples. The
#' overall mean uses only unflagged bridge values when
#' `target_excludes_flagged = TRUE`. Factors are capped to `cap` and applied
#' to every analyte of the batch. Factors are stored in
#' `qc(x)$normalization`.
#'
#' @param x An arrayset or a data frame accepted by [as_arrayset()].
#' @param method See Details.
#' @param scale `"none"`, `"log2"`, `"zscore"`, `"robust_z"` (median/MAD),
#'   `"minmax"` or `"percentile"`; applied per analyte after normalization.
#' @param by `NULL` (all samples together) or a sample column (e.g.
#'   `"array"` for within-slide normalization of chambered arrays).
#' @param layer Input layer. Default: `corrected` if present, else `raw`.
#' @param reference Analyte IDs or a regular expression selecting reference
#'   analytes for `"reference"` and `"bridge"`. Default: IgG spots/bead for
#'   the source.
#' @param exclude Sample IDs (or a logical vector) left unnormalized, e.g.
#'   samples flagged by [qc_reference()]. Their values are copied unchanged.
#' @param bridge_samples Bridge samples: a regular expression on
#'   `samples$sample` / `sample_id`, or sample IDs. Default: samples of type
#'   `"bridge"`.
#' @param batch Sample column(s) defining batches for `"bridge"`.
#' @param cap Lower and upper limit of bridge factors.
#' @param target_excludes_flagged Use only unflagged bridge values for the
#'   overall target.
#' @param log_floor Values below this are set to it before `log2`.
#' @param ... Passed to [as_arrayset()] when `x` is a data frame.
#' @return The arrayset with a `normalized` layer.
#' @export
normalize <- function(x, method = c("quantile", "none", "median", "total", "cyclicloess", "reference", "bridge"),
                      scale = c("none", "log2", "zscore", "robust_z", "minmax", "percentile"),
                      by = NULL, layer = NULL, reference = NULL, exclude = NULL,
                      bridge_samples = NULL, batch = NULL, cap = c(0.8, 1.3),
                      target_excludes_flagged = TRUE, log_floor = 1, ...) {
  x <- as_arrayset(x, ...)
  method <- match.arg(method)
  scale <- match.arg(scale)
  if (is.null(layer)) layer <- if ("corrected" %in% names(x$layers)) "corrected" else "raw"
  m <- .get_layer(x, layer)
  out <- m
  keep <- rep(TRUE, ncol(m))
  if (!is.null(exclude)) {
    keep[.resolve_index(exclude, x$samples$sample_id, "sample")] <- FALSE
    message("Leaving ", sum(!keep), " sample(s) unnormalized: ", paste(colnames(m)[!keep], collapse = ", "))
  }
  factors <- NULL

  if (method == "bridge") {
    res <- .bridge(x, m, reference, bridge_samples, batch, cap, target_excludes_flagged)
    out <- res$out
    out[, !keep] <- m[, !keep]
    factors <- res$factors
  } else if (method != "none") {
    ref_idx <- if (method == "reference") .reference_rows(x, reference) else NULL
    strata <- if (is.null(by)) rep("all", ncol(m)) else {
      if (!by %in% names(x$samples)) stop("by column '", by, "' not in samples.", call. = FALSE)
      as.character(x$samples[[by]])
    }
    for (s in unique(strata[keep])) {
      cols <- which(strata == s & keep)
      r <- .normalize_block(m[, cols, drop = FALSE], method, ref_idx)
      out[, cols] <- r$out
      if (!is.null(r$factor)) factors <- rbind(factors, data.frame(sample_id = colnames(m)[cols], stratum = s,
                                                                    factor = r$factor, row.names = NULL))
    }
  }
  out <- .scale(out, scale, log_floor)
  x <- .set_layer(x, "normalized", out)
  if (!is.null(factors)) x$qc$normalization <- factors
  message("Normalized ", layer, " layer: method = ", method, ", scale = ", scale,
          if (!is.null(by)) paste0(", by = ", by), ".")
  .add_log(x, "normalize", list(method = method, scale = scale, by = by, layer = layer,
                                reference = reference, exclude = exclude, batch = batch, cap = cap))
}

.normalize_block <- function(m, method, ref_idx) {
  if (ncol(m) < 2 && method %in% c("quantile", "cyclicloess")) return(list(out = m))
  switch(method,
    quantile = list(out = limma::normalizeQuantiles(m)),
    median = {
      med <- apply(m, 2, stats::median, na.rm = TRUE)
      f <- stats::median(med) / med
      list(out = sweep(m, 2, f, `*`), factor = f)
    },
    total = {
      tot <- colSums(m, na.rm = TRUE)
      f <- mean(tot) / tot
      list(out = sweep(m, 2, f, `*`), factor = f)
    },
    cyclicloess = {
      l <- limma::normalizeCyclicLoess(log2(pmax(m, 1)), method = "fast")
      list(out = 2^l)
    },
    reference = {
      rm <- colMeans(m[ref_idx, , drop = FALSE], na.rm = TRUE)
      if (any(!is.finite(rm) | rm <= 0)) stop("Reference signal is missing or <= 0 in: ",
                                               paste(colnames(m)[!is.finite(rm) | rm <= 0], collapse = ", "),
                                               ". Exclude these samples (exclude =) or pick another method.", call. = FALSE)
      f <- mean(rm) / rm
      list(out = sweep(m, 2, f, `*`), factor = f)
    }
  )
}

.reference_rows <- function(x, reference) {
  if (is.null(reference) && any(x$analytes$type == "reference")) {
    return(which(x$analytes$type == "reference"))
  }
  reference <- reference %||% x$meta$reference
  if (is.null(reference)) {
    idx <- integer()
  } else if (all(reference %in% x$analytes$analyte_id)) {
    idx <- match(reference, x$analytes$analyte_id)
  } else {
    idx <- which(grepl(paste(reference, collapse = "|"), x$analytes$analyte_id, perl = TRUE))
  }
  if (!length(idx)) stop("No reference analytes found",
                         if (!is.null(reference)) paste0(" for '", paste(reference, collapse = "', '"), "'"),
                         ". Set reference = analyte IDs or a pattern.", call. = FALSE)
  idx
}

.bridge <- function(x, m, reference, bridge_samples, batch, cap, target_excludes_flagged) {
  ref_idx <- .reference_rows(x, reference)
  smp <- x$samples
  is_bridge <- if (is.null(bridge_samples)) smp$type == "bridge" else if (all(bridge_samples %in% smp$sample_id)) {
    smp$sample_id %in% bridge_samples
  } else {
    lab <- if (!is.null(smp$sample)) smp$sample else smp$sample_id
    grepl(paste(bridge_samples, collapse = "|"), lab, perl = TRUE)
  }
  if (!any(is_bridge)) stop("No bridge samples found; set bridge_samples.", call. = FALSE)
  batch <- batch %||% x$meta$batch
  if (is.null(batch)) stop("Bridge normalization needs batch = sample column(s).", call. = FALSE)
  miss <- setdiff(batch, names(smp))
  if (length(miss)) stop("Batch column(s) not in samples: ", paste(miss, collapse = ", "), call. = FALSE)
  b <- do.call(paste, c(lapply(batch, function(cc) smp[[cc]]), sep = " | "))
  refv <- colMeans(m[ref_idx, , drop = FALSE], na.rm = TRUE)
  tv <- m[ref_idx, is_bridge, drop = FALSE]
  if (target_excludes_flagged && !is.null(x$flags)) tv[x$flags[ref_idx, is_bridge, drop = FALSE]] <- NA
  target <- mean(tv, na.rm = TRUE)
  bm <- tapply(refv[is_bridge], b[is_bridge], mean, na.rm = TRUE)
  raw_f <- target / bm
  f <- pmin(pmax(raw_f, cap[1]), cap[2])
  nob <- setdiff(unique(b), names(bm))
  if (length(nob)) warning("No bridge samples in batch(es) ", paste(nob, collapse = ", "), "; left unscaled.", call. = FALSE)
  fs <- ifelse(b %in% names(f), f[b], 1)
  out <- sweep(m, 2, fs, `*`)
  factors <- data.frame(batch = names(bm), n_bridge = as.integer(table(b[is_bridge])[names(bm)]),
                        bridge_mean = as.numeric(bm), target = target, raw_factor = as.numeric(raw_f),
                        factor = as.numeric(f), capped = as.numeric(raw_f) != as.numeric(f),
                        cap_low = cap[1], cap_high = cap[2],
                        row.names = NULL, stringsAsFactors = FALSE)
  if (any(factors$capped)) message(sum(factors$capped), " of ", nrow(factors), " batch factors capped to [",
                                   cap[1], ", ", cap[2], "].")
  list(out = out, factors = factors)
}

.scale <- function(m, scale, log_floor = 1) {
  if (scale == "none") return(m)
  if (scale == "log2") return(log2(pmax(m, log_floor)))
  f <- switch(scale,
    zscore = function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE),
    robust_z = function(v) (v - stats::median(v, na.rm = TRUE)) / stats::mad(v, na.rm = TRUE),
    minmax = function(v) { r <- range(v, na.rm = TRUE); (v - r[1]) / (r[2] - r[1]) },
    percentile = function(v) { r <- rank(v, na.last = "keep"); 100 * r / sum(!is.na(v)) }
  )
  out <- t(apply(m, 1, f))
  out[!is.finite(out)] <- NA
  dimnames(out) <- dimnames(m)
  out
}

#' Check the reference (IgG) signal of each sample
#'
#' Flags samples whose mean reference signal is below `min_ratio` times the
#' median over samples (the old `multinorm()` warning, but as a QC table
#' instead of a side effect). Results go to `qc(x)$reference`; nothing is
#' excluded. Pass the flagged IDs to `normalize(exclude = )` or drop them
#' with `x[, !qc(x)$reference$low]`.
#'
#' @param x An arrayset.
#' @param reference Analyte IDs or pattern; default IgG references.
#' @param layer Layer to check (default `"raw"`).
#' @param min_ratio Ratio to the median below which a sample is flagged.
#' @return The arrayset, with `qc(x)$reference`.
#' @export
qc_reference <- function(x, reference = NULL, layer = "raw", min_ratio = 0.25) {
  .check_arrayset(x)
  m <- .get_layer(x, layer)
  idx <- .reference_rows(x, reference)
  rm <- colMeans(m[idx, , drop = FALSE], na.rm = TRUE)
  med <- stats::median(rm, na.rm = TRUE)
  tab <- data.frame(sample_id = colnames(m), group = x$samples$group, reference_mean = rm,
                    ratio_to_median = rm / med, sample_median = apply(m, 2, stats::median, na.rm = TRUE),
                    row.names = NULL, stringsAsFactors = FALSE)
  tab$low <- is.na(tab$ratio_to_median) | tab$ratio_to_median < min_ratio
  x$qc$reference <- tab
  if (any(tab$low)) {
    message(sum(tab$low), " sample(s) with low reference signal: ", paste(tab$sample_id[tab$low], collapse = ", "),
            ". See qc(x)$reference.")
  } else {
    message("All samples have reference signal >= ", min_ratio, " x median.")
  }
  .add_log(x, "qc_reference", list(reference = reference, layer = layer, min_ratio = min_ratio))
}

#' Plot the effect of normalization
#'
#' Draws log2 boxplots of each sample before and after normalization, and,
#' after bridge normalization, the batch factors with their cap.
#'
#' @param x An arrayset with a `normalized` layer.
#' @param before Layer to compare with (default: the input layer used).
#' @param max_samples Plot at most this many samples (evenly spaced).
#' @return `x`, invisibly.
#' @export
plot_normalization <- function(x, before = NULL, max_samples = 60) {
  .check_arrayset(x)
  if (!"normalized" %in% names(x$layers)) stop("Run normalize() first.", call. = FALSE)
  before <- before %||% if ("corrected" %in% names(x$layers)) "corrected" else "raw"
  n <- ncol(x$layers$raw)
  cols <- unique(round(seq(1, n, length.out = min(n, max_samples))))
  fac <- x$qc$normalization
  bridge <- !is.null(fac) && "batch" %in% names(fac)
  op <- graphics::par(mfrow = c(if (bridge) 3 else 2, 1), mar = c(3, 4, 2, 1))
  on.exit(graphics::par(op))
  lg <- function(m) log2(pmax(m[, cols, drop = FALSE], 1))
  graphics::boxplot(lg(x$layers[[before]]), outline = FALSE, las = 2, xaxt = "n",
                    main = paste("Before:", before), ylab = "log2")
  aft <- x$layers$normalized[, cols, drop = FALSE]
  graphics::boxplot(if (min(aft, na.rm = TRUE) < 0 || max(aft, na.rm = TRUE) < 30) aft else lg(x$layers$normalized),
                    outline = FALSE, las = 2, xaxt = "n", main = "After: normalized")
  if (bridge) {
    graphics::plot(fac$raw_factor, pch = 19, col = ifelse(fac$capped, "red", "black"), xaxt = "n",
                   xlab = "", ylab = "factor", main = "Bridge factors (red = capped)")
    graphics::abline(h = c(fac$cap_low[1], fac$cap_high[1]), lty = 2)
    graphics::axis(1, at = seq_len(nrow(fac)), labels = fac$batch, las = 2, cex.axis = 0.6)
  }
  invisible(x)
}
