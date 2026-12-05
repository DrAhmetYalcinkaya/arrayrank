#' The arrayset object
#'
#' An `arrayset` holds every processing stage of one experiment. It is a plain
#' S3 list with these parts:
#'
#' * `layers`: named list of analyte x sample numeric matrices (`raw`,
#'   `corrected`, `normalized`, `denoised`), all with the same dimensions.
#' * `samples`: one row per sample. Always has `sample_id`, `group` and
#'   `type` (`"sample"`, `"blank"` or `"bridge"`), plus any key-file columns.
#' * `analytes`: one row per analyte. Always has `analyte_id`, `name` and
#'   `type` (`"analyte"`, `"control"`, `"reference"` or `"blank"`).
#' * `flags`: optional logical analyte x sample matrix of flagged values.
#' * `qc`: named list of QC tables (discordant duplicates, low-value counts,
#'   reference checks, normalization factors...).
#' * `meta`: source information (`source`, `layout`, default `reference`).
#' * `log`: each processing step with its parameters, in order.
#'
#' Build one with [read_gpr()], [read_luminex()] or [as_arrayset()]. Read it
#' back with [get_data()], [qc()] and [export_xlsx()].
#'
#' @name arrayset
NULL

.layer_order <- c("raw", "corrected", "normalized", "denoised")

new_arrayset <- function(raw, samples, analytes, flags = NULL, qc = list(),
                         meta = list(), log = list()) {
  raw <- as.matrix(raw)
  storage.mode(raw) <- "double"
  if (is.null(rownames(raw))) rownames(raw) <- analytes$analyte_id
  if (is.null(colnames(raw))) colnames(raw) <- samples$sample_id
  samples <- .std_samples(samples)
  analytes <- .std_analytes(analytes, rownames(raw))
  if (anyDuplicated(samples$sample_id)) {
    stop("Sample IDs must be unique. Duplicated: ",
         paste(utils::head(unique(samples$sample_id[duplicated(samples$sample_id)]), 5),
               collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(analytes$analyte_id)) {
    stop("Analyte IDs must be unique. Duplicated: ",
         paste(utils::head(unique(analytes$analyte_id[duplicated(analytes$analyte_id)]), 5),
               collapse = ", "), call. = FALSE)
  }
  stopifnot(identical(colnames(raw), samples$sample_id),
            identical(rownames(raw), analytes$analyte_id))
  x <- structure(list(layers = list(raw = raw), samples = samples,
                      analytes = analytes, flags = flags, qc = qc,
                      meta = meta, log = log),
                 class = "arrayset")
  x
}

.std_samples <- function(samples) {
  samples <- as.data.frame(samples, stringsAsFactors = FALSE)
  rownames(samples) <- NULL
  samples$sample_id <- as.character(samples$sample_id)
  if (is.null(samples$group)) samples$group <- NA_character_
  samples$group <- as.character(samples$group)
  if (is.null(samples$type)) samples$type <- "sample"
  samples$type[is.na(samples$type)] <- "sample"
  front <- c("sample_id", "group", "type")
  samples[, c(front, setdiff(names(samples), front)), drop = FALSE]
}

.std_analytes <- function(analytes, ids) {
  if (is.null(analytes)) analytes <- data.frame(analyte_id = ids)
  analytes <- as.data.frame(analytes, stringsAsFactors = FALSE)
  rownames(analytes) <- NULL
  analytes$analyte_id <- as.character(analytes$analyte_id)
  if (is.null(analytes$name)) analytes$name <- analytes$analyte_id
  if (is.null(analytes$type)) analytes$type <- "analyte"
  analytes$type[is.na(analytes$type)] <- "analyte"
  front <- c("analyte_id", "name", "type")
  analytes[, c(front, setdiff(names(analytes), front)), drop = FALSE]
}

#' @export
print.arrayset <- function(x, ...) {
  cat("<arrayset> ", nrow(x$analytes), " analytes x ", nrow(x$samples),
      " samples", if (!is.null(x$meta$source)) paste0(" (", x$meta$source,
      if (!is.null(x$meta$layout)) paste0(", ", x$meta$layout), ")"), "\n", sep = "")
  cat("Layers: ", paste(names(x$layers), collapse = " -> "), "\n", sep = "")
  g <- table(x$samples$group, useNA = "ifany")
  if (length(g)) {
    cat("Groups: ", paste0(names(g), " (", g, ")", collapse = ", "), "\n", sep = "")
  }
  ty <- table(x$analytes$type)
  if (length(ty) > 1) cat("Analyte types: ", paste0(names(ty), " (", ty, ")", collapse = ", "), "\n", sep = "")
  if (length(x$qc)) cat("QC: ", paste(names(x$qc), collapse = ", "), "\n", sep = "")
  if (length(x$log)) cat("Steps: ", paste(vapply(x$log, `[[`, "", "step"), collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' Test whether an object is an arrayset
#' @param x Any object.
#' @return `TRUE` or `FALSE`.
#' @export
is_arrayset <- function(x) inherits(x, "arrayset")

#' @export
dim.arrayset <- function(x) c(nrow(x$analytes), nrow(x$samples))

#' Subset an arrayset
#'
#' `x[i, j]` keeps analytes `i` and samples `j` in every layer, the flags and
#' the metadata tables. Both can be logical, numeric or character IDs.
#'
#' @param x An arrayset.
#' @param i Analytes to keep.
#' @param j Samples to keep.
#' @param ... Unused.
#' @param drop Unused.
#' @return An arrayset.
#' @export
`[.arrayset` <- function(x, i, j, ..., drop = FALSE) {
  ai <- if (missing(i)) seq_len(nrow(x$analytes)) else .resolve_index(i, x$analytes$analyte_id, "analyte")
  sj <- if (missing(j)) seq_len(nrow(x$samples)) else .resolve_index(j, x$samples$sample_id, "sample")
  x$layers <- lapply(x$layers, function(m) m[ai, sj, drop = FALSE])
  if (!is.null(x$flags)) x$flags <- x$flags[ai, sj, drop = FALSE]
  x$analytes <- x$analytes[ai, , drop = FALSE]
  x$samples <- x$samples[sj, , drop = FALSE]
  rownames(x$analytes) <- NULL
  rownames(x$samples) <- NULL
  x
}

.resolve_index <- function(i, ids, what) {
  if (is.character(i)) {
    miss <- setdiff(i, ids)
    if (length(miss)) stop("Unknown ", what, "(s): ", paste(utils::head(miss, 5), collapse = ", "), call. = FALSE)
    return(match(i, ids))
  }
  if (is.logical(i)) {
    if (length(i) != length(ids)) stop("Logical ", what, " index has the wrong length.", call. = FALSE)
    return(which(i))
  }
  i
}

#' Access the QC tables of an arrayset
#' @param x An arrayset.
#' @return A named list of QC tables.
#' @export
qc <- function(x) {
  .check_arrayset(x)
  x$qc
}

#' Names of the layers in an arrayset
#' @param x An arrayset.
#' @return Character vector of layer names, in processing order.
#' @export
layers <- function(x) {
  .check_arrayset(x)
  names(x$layers)
}

.check_arrayset <- function(x) {
  if (!is_arrayset(x)) stop("Expected an arrayset; build one with read_gpr(), read_luminex() or as_arrayset().", call. = FALSE)
  invisible(x)
}

.last_layer <- function(x) {
  nm <- names(x$layers)
  nm[length(nm)]
}

.get_layer <- function(x, layer = NULL) {
  if (is.null(layer)) layer <- .last_layer(x)
  layer <- match.arg(layer, names(x$layers))
  x$layers[[layer]]
}

.set_layer <- function(x, name, mat) {
  dimnames(mat) <- dimnames(x$layers$raw)
  x$layers[[name]] <- mat
  # keep processing order
  ord <- c(intersect(.layer_order, names(x$layers)), setdiff(names(x$layers), .layer_order))
  x$layers <- x$layers[ord]
  # later layers derived from an earlier one are stale once it changes
  later <- .layer_order[match(name, .layer_order) < match(.layer_order, .layer_order)]
  stale <- intersect(later[!is.na(later)], names(x$layers))
  if (length(stale)) {
    message("Dropping layer(s) built on the old ", name, " layer: ", paste(stale, collapse = ", "))
    x$layers[stale] <- NULL
  }
  x
}

.add_log <- function(x, step, params) {
  x$log[[length(x$log) + 1]] <- list(step = step, params = params, time = Sys.time())
  x
}

#' Get data from an arrayset in wide or long shape
#'
#' @param x An arrayset.
#' @param layer One or more layer names. `NULL` (default) returns the last
#'   layer that exists, so skipped steps are never an error.
#' @param format `"wide"` or `"long"`.
#' @param samples_as_rows For `"wide"`: `FALSE` (default) puts analytes in
#'   rows and samples in columns; `TRUE` puts samples in rows, preceded by the
#'   sample metadata.
#' @param meta Include sample metadata columns (long and samples-as-rows only).
#' @param types Analyte types to return, or `NULL` for all.
#' @return For one layer, a data frame. For several layers in wide format, a
#'   named list of data frames. Long format is one data frame with columns
#'   `sample_id`, `group`, `analyte`, `layer`, `value` and the sample metadata.
#' @export
#' @examples
#' df <- data.frame(analyte = c("A", "B"), S1 = c(1, 2), S2 = c(3, 4))
#' x <- as_arrayset(df, groups = c("ctrl", "case"))
#' get_data(x, format = "long")
get_data <- function(x, layer = NULL, format = c("wide", "long"),
                     samples_as_rows = FALSE, meta = TRUE, types = NULL) {
  .check_arrayset(x)
  format <- match.arg(format)
  if (is.null(layer)) layer <- .last_layer(x)
  bad <- setdiff(layer, names(x$layers))
  if (length(bad)) stop("Layer(s) not in this arrayset: ", paste(bad, collapse = ", "),
                        ". Available: ", paste(names(x$layers), collapse = ", "), call. = FALSE)
  keep <- if (is.null(types)) rep(TRUE, nrow(x$analytes)) else x$analytes$type %in% types
  if (format == "long") {
    out <- lapply(layer, function(l) {
      m <- x$layers[[l]][keep, , drop = FALSE]
      data.frame(sample_id = rep(colnames(m), each = nrow(m)),
                 analyte = rep(rownames(m), times = ncol(m)),
                 layer = l, value = as.vector(m), stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, out)
    smeta <- if (meta) x$samples else x$samples[, c("sample_id", "group"), drop = FALSE]
    out <- merge(smeta, out, by = "sample_id", sort = FALSE)
    front <- c("sample_id", "group", "analyte", "layer", "value")
    out <- out[order(match(out$layer, layer), match(out$sample_id, x$samples$sample_id),
                     match(out$analyte, x$analytes$analyte_id)),
               c(front, setdiff(names(out), front))]
    rownames(out) <- NULL
    return(out)
  }
  res <- lapply(layer, function(l) {
    m <- x$layers[[l]][keep, , drop = FALSE]
    if (samples_as_rows) {
      d <- as.data.frame(t(m), check.names = FALSE)
      smeta <- if (meta) x$samples else x$samples[, c("sample_id", "group"), drop = FALSE]
      d <- cbind(smeta, d)
    } else {
      d <- cbind(data.frame(analyte = rownames(m), stringsAsFactors = FALSE),
                 as.data.frame(m, check.names = FALSE))
    }
    rownames(d) <- NULL
    d
  })
  names(res) <- layer
  if (length(res) == 1) res[[1]] else res
}

#' Write an arrayset to an Excel workbook
#'
#' Writes one sheet per layer (by default Raw, Corrected and Normalized, as
#' the old `assemble.output()` did), plus a Samples and an Analytes sheet.
#'
#' @param x An arrayset.
#' @param file Output `.xlsx` path.
#' @param layers Layers to write; default all.
#' @param meta_rows If `TRUE`, sample metadata (group, sample...) is written
#'   as the first rows above the values, as in earlier releases. Excel then
#'   stores the values as text, so the default is `FALSE`: metadata goes to
#'   the Samples sheet and values stay numeric.
#' @param samples_as_rows Write samples as rows instead of columns.
#' @return `file`, invisibly.
#' @export
export_xlsx <- function(x, file = "Data_complete.xlsx", layers = NULL,
                        meta_rows = FALSE, samples_as_rows = FALSE) {
  .check_arrayset(x)
  if (is.null(layers)) layers <- names(x$layers)
  sheets <- lapply(layers, function(l) {
    if (samples_as_rows) return(get_data(x, l, samples_as_rows = TRUE))
    d <- get_data(x, l)
    if (!meta_rows) return(d)
    mcols <- setdiff(names(x$samples), "sample_id")
    top <- as.data.frame(t(x$samples[, mcols, drop = FALSE]), stringsAsFactors = FALSE)
    names(top) <- x$samples$sample_id
    top <- cbind(analyte = mcols, top)
    d[] <- lapply(d, as.character)
    rbind(top, d)
  })
  names(sheets) <- tools::toTitleCase(layers)
  sheets$Samples <- x$samples
  sheets$Analytes <- x$analytes
  writexl::write_xlsx(sheets, file)
  message("Wrote ", paste(names(sheets), collapse = ", "), " to ", file)
  invisible(file)
}
