#' Correct low and negative values
#'
#' Writes the `corrected` layer. Every method keeps values below `floor` at
#' or below `floor`, and none ranks a more negative value above a less
#' negative one. Values at or above `floor` and `NA` values are unchanged.
#'
#' Methods for values below `floor` (`f`):
#' * `"compress"` (default): `f/2 + (f/2) / (1 + (f - x) / softness)`. Smooth
#'   and strictly order-preserving: equal to `f` at `x = f`, approaching `f/2`
#'   as `x` falls (-5000 becomes 5.01; the old `"computed"` rule gave 490),
#'   and distinct inputs stay distinct, so quantile normalization does not
#'   average them into one tied value.
#' * `"floor"`: exactly `f` (the old `"fixed"` rule).
#' * `"random"`: uniform values between `f/2` and `f`, assigned in the order of
#'   the original values so ranks are kept. Set `seed` for repeatable results.
#' * `"none"`: unchanged (for sources without negatives).
#'
#' The number of replaced values per sample is stored in
#' `qc(x)$low_corrected`.
#'
#' @param x An arrayset or a data frame accepted by [as_arrayset()].
#' @param floor Threshold (default 10).
#' @param method `"compress"`, `"floor"`, `"random"` or `"none"`.
#' @param softness Scale of the compress curve (default `floor`).
#' @param seed Seed for `"random"`.
#' @param layer Input layer (default `"raw"`).
#' @param ... Passed to [as_arrayset()] when `x` is a data frame.
#' @return The arrayset with a `corrected` layer.
#' @export
#' @examples
#' x <- as_arrayset(data.frame(analyte = c("A", "B", "C"), S1 = c(-5000, 3, 400)))
#' get_data(correct_low(x), "corrected")
correct_low <- function(x, floor = 10, method = c("compress", "floor", "random", "none"),
                        softness = floor, seed = NULL, layer = "raw", ...) {
  x <- as_arrayset(x, ...)
  method <- match.arg(method)
  m <- .get_layer(x, layer)
  low <- !is.na(m) & m < floor
  out <- m
  if (method == "compress") {
    out[low] <- floor / 2 + (floor / 2) / (1 + (floor - m[low]) / softness)
  } else if (method == "floor") {
    out[low] <- floor
  } else if (method == "random") {
    if (!is.null(seed)) {
      old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
      on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
      set.seed(seed)
    }
    for (j in seq_len(ncol(m))) {
      idx <- which(low[, j])
      if (!length(idx)) next
      r <- sort(stats::runif(length(idx), floor / 2, floor))
      out[idx[order(m[idx, j])], j] <- r
    }
  }
  x <- .set_layer(x, "corrected", out)
  x$qc$low_corrected <- data.frame(sample_id = colnames(m), n_replaced = if (method == "none") 0L else colSums(low),
                                   pct_replaced = if (method == "none") 0 else round(100 * colMeans(low), 2),
                                   row.names = NULL)
  message(sum(low), " values below ", floor, " ", if (method == "none") "left unchanged" else paste0("corrected (", method, ")"), ".")
  .add_log(x, "correct_low", list(floor = floor, method = method, softness = softness, seed = seed, layer = layer))
}
