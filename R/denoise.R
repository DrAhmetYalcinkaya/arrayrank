#' Subtract a noise level
#'
#' Estimates a noise level and subtracts it, flooring results at zero. Writes
#' the `denoised` layer. Every hit function also takes `denoise = "<method>"`,
#' which runs this first on the chosen layer.
#'
#' Methods (noise per analyte unless noted):
#' * `"control_mean_sd"`: control mean + `k` x SD (needs `controls`).
#' * `"control_quantile"`: control `q` quantile (needs `controls`).
#' * `"robust"`: median + `k` x MAD over all samples; no controls needed.
#' * `"blank"`: built-in blanks, no extra input. `blank_source` picks which:
#'   - `"spots"`: per sample, the `q` quantile of the sample's own blank
#'     spots (Buffer/ND on HuProt, EMPTY on chambered blocks), stored by
#'     [read_gpr()] as `samples$blank_level` and carried into the layer's
#'     scale by the sample's own raw-to-layer mapping.
#'   - `"analytes"`: per sample, the highest blank analyte (e.g. the Luminex
#'     `Empty` bead) in the layer.
#'   - `"wells"`: per analyte (and batch), mean + `k` x SD of blank samples
#'     (e.g. Luminex blank wells, Buffer chambers).
#'   - `"auto"` (default): spots, then analytes, then wells, whichever exists.
#'
#' @param x An arrayset or a data frame accepted by [as_arrayset()].
#' @param method See Details.
#' @param k Multiplier for SD or MAD.
#' @param q Quantile for `"control_quantile"`.
#' @param controls Control group label(s).
#' @param layer Input layer (default: the last one, excluding `denoised`).
#' @param blank_source For `"blank"`: `"auto"`, `"spots"`, `"analytes"` or
#'   `"wells"`.
#' @param batch Sample column(s) to estimate `"wells"` noise per batch.
#' @param group_by Sample column holding the `controls` labels (default
#'   `"group"`).
#' @param group_col Used with data frames.
#' @param ... Passed to [as_arrayset()] when `x` is a data frame.
#' @return The arrayset with a `denoised` layer; the noise levels are in
#'   `qc(x)$denoise`.
#' @export
denoise <- function(x, method = c("control_mean_sd", "control_quantile", "robust", "blank"),
                    k = 2, q = 0.95, controls = NULL, layer = NULL,
                    blank_source = c("auto", "spots", "analytes", "wells"),
                    batch = NULL, group_by = "group", group_col = NULL, ...) {
  x <- as_arrayset(x, group_col = group_col, ...)
  x_in <- x
  x <- .use_grouping(x, group_by)
  method <- match.arg(method)
  blank_source <- match.arg(blank_source)
  if (is.null(layer)) layer <- utils::tail(setdiff(names(x$layers), "denoised"), 1)
  m <- .get_layer(x, layer)
  smp <- x$samples
  real <- smp$type == "sample"
  noise_per <- "analyte"

  if (method %in% c("control_mean_sd", "control_quantile")) {
    if (is.null(controls)) stop("Method '", method, "' needs controls.", call. = FALSE)
    ci <- which(smp$group %in% controls)
    if (!length(ci)) stop("Control group(s) not found: ", paste(controls, collapse = ", "), call. = FALSE)
    cm <- m[, ci, drop = FALSE]
    noise <- if (method == "control_mean_sd") {
      s <- apply(cm, 1, stats::sd, na.rm = TRUE)
      s[is.na(s)] <- 0
      rowMeans(cm, na.rm = TRUE) + k * s
    } else apply(cm, 1, stats::quantile, probs = q, na.rm = TRUE, names = FALSE)
    nm <- matrix(noise, nrow(m), ncol(m))
  } else if (method == "robust") {
    sm <- m[, real, drop = FALSE]
    noise <- apply(sm, 1, stats::median, na.rm = TRUE) + k * apply(sm, 1, stats::mad, na.rm = TRUE)
    nm <- matrix(noise, nrow(m), ncol(m))
  } else {
    src <- blank_source
    if (src == "auto") {
      src <- if (!is.null(smp$blank_level) && any(!is.na(smp$blank_level))) "spots"
        else if (any(x$analytes$type == "blank")) "analytes"
        else if (any(smp$type == "blank")) "wells"
        else stop("No blanks found (no blank spots, blank analytes or blank samples).", call. = FALSE)
    }
    if (src == "spots") {
      if (is.null(smp$blank_level)) stop("No blank spot levels; these come from read_gpr().", call. = FALSE)
      raw <- x$layers$raw
      noise <- vapply(seq_len(ncol(m)), function(j) .map_level(raw[, j], m[, j], smp$blank_level[j]), 0)
      nm <- matrix(noise, nrow(m), ncol(m), byrow = TRUE)
      noise_per <- "sample"
    } else if (src == "analytes") {
      bi <- which(x$analytes$type == "blank")
      if (!length(bi)) stop("No blank analytes (type 'blank').", call. = FALSE)
      noise <- suppressWarnings(apply(m[bi, , drop = FALSE], 2, max, na.rm = TRUE))
      noise[!is.finite(noise)] <- 0
      nm <- matrix(noise, nrow(m), ncol(m), byrow = TRUE)
      noise_per <- "sample"
    } else {
      bl <- smp$type == "blank"
      if (!any(bl)) stop("No blank samples (type 'blank').", call. = FALSE)
      batch <- batch %||% x$meta$batch
      b <- if (is.null(batch)) rep("all", ncol(m)) else do.call(paste, c(lapply(batch, function(cc) smp[[cc]]), sep = " | "))
      nm <- matrix(0, nrow(m), ncol(m))
      noise <- list()
      for (bb in unique(b)) {
        cols <- which(b == bb)
        bcols <- which(b == bb & bl)
        if (!length(bcols)) bcols <- which(bl)
        bm <- m[, bcols, drop = FALSE]
        s <- apply(bm, 1, stats::sd, na.rm = TRUE)
        s[is.na(s)] <- 0
        nv <- rowMeans(bm, na.rm = TRUE) + k * s
        nv[!is.finite(nv)] <- 0
        nm[, cols] <- nv
        noise[[bb]] <- nv
      }
      noise <- as.data.frame(noise, check.names = FALSE)
      noise_per <- "analyte x batch"
    }
    method <- paste0("blank (", src, ")")
  }
  out <- m - nm
  out[!is.na(out) & out < 0] <- 0
  x_in$layers <- x$layers
  x <- .set_layer(x_in, "denoised", out)
  x$qc$denoise <- if (noise_per == "sample") {
    data.frame(sample_id = colnames(m), noise = noise, row.names = NULL)
  } else if (is.data.frame(noise)) {
    cbind(analyte_id = rownames(m), noise, row.names = NULL)
  } else data.frame(analyte_id = rownames(m), noise = noise, row.names = NULL)
  message("Denoised ", layer, " layer: ", method, ", noise per ", noise_per, ".")
  .add_log(x, "denoise", list(method = method, k = k, q = q, controls = controls, layer = layer, batch = batch))
}

# carry a raw-scale level into another layer's scale through a sample's own
# raw -> layer mapping (exact for any monotone per-sample transform)
.map_level <- function(raw, lay, level) {
  if (is.na(level)) return(0)
  ok <- is.finite(raw) & is.finite(lay)
  if (sum(ok) < 2 || isTRUE(all.equal(raw[ok], lay[ok]))) return(level)
  suppressWarnings(stats::approx(raw[ok], lay[ok], xout = level, rule = 2, ties = mean)$y)
}
