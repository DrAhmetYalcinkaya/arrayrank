#' Build an arrayset from any wide or long data frame
#'
#' Use this for data that does not come from a GPR or Luminex file. Every hit
#' function calls it internally, so a plain data frame works anywhere an
#' arrayset does.
#'
#' Three shapes are recognised (`format = "auto"`):
#'
#' * **long**: one row per sample and analyte, with `sample_col`,
#'   `analyte_col` and `value_col`.
#' * **wide, samples as rows**: one row per sample, `sample_col` and
#'   optionally `group_col`, then one numeric column per analyte.
#' * **wide, analytes as rows**: the first column holds analyte names and
#'   every other column is a sample. Groups come from `groups`, from `samples`,
#'   or (as in earlier releases) from a first row of group labels.
#'
#' @param df A data frame (or tibble).
#' @param format `"auto"`, `"long"`, `"wide"` (samples as rows) or
#'   `"wide_analytes"` (analytes as rows).
#' @param sample_col,group_col,analyte_col,value_col Column names. When
#'   `NULL`, common names are tried (`sample_id`, `Sample`, `Array`...;
#'   `group`, `Group`, `cohort`...; `analyte`; `value`).
#' @param meta_cols Extra sample metadata columns in samples-as-rows data.
#'   Non-numeric columns are always treated as metadata; list numeric ones
#'   such as age here so they are never scored as analytes.
#' @param groups Group labels, one per sample, for analytes-as-rows data.
#' @param samples Optional sample table with a `sample_id` column (and
#'   `group`, ...), joined to the data.
#' @param layer Layer the values are stored in (default `"raw"`).
#' @return An arrayset.
#' @export
#' @examples
#' tidy <- data.frame(Sample = paste0("S", 1:4), Group = c("C", "C", "P", "P"),
#'                    Age = c(30, 40, 50, 60), IL6 = c(1, 2, 30, 4), TNF = c(5, 6, 7, 80))
#' as_arrayset(tidy, meta_cols = "Age")
as_arrayset <- function(df, format = c("auto", "long", "wide", "wide_analytes"),
                        sample_col = NULL, group_col = NULL, analyte_col = NULL,
                        value_col = NULL, meta_cols = NULL, groups = NULL,
                        samples = NULL, layer = "raw") {
  if (is_arrayset(df)) return(df)
  if (is.matrix(df)) df <- cbind(data.frame(analyte = rownames(df) %||% seq_len(nrow(df))),
                                 as.data.frame(df, check.names = FALSE))
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  format <- match.arg(format)
  nm <- names(df)
  sample_col <- sample_col %||% .first_present(nm, c("sample_id", "Sample_ID", "sample", "Sample", "Array", "array"))
  group_col <- group_col %||% .first_present(nm, c("group", "Group", "cohort", "Cohort"))
  analyte_col <- analyte_col %||% .first_present(nm, c("analyte", "Analyte", "analyte_id", "Protein", "protein", "bead", "antigen_name"))
  value_col <- value_col %||% .first_present(nm, c("value", "Value", "mfi", "MFI", "intensity"))

  if (format == "auto") {
    format <- if (!is.null(analyte_col) && !is.null(value_col) && !is.null(sample_col)) "long"
      else if (!is.null(sample_col)) "wide"
      else "wide_analytes"
  }

  if (format == "long") {
    for (cc in c("sample_col", "analyte_col", "value_col")) {
      if (is.null(get(cc))) stop("Long data needs ", cc, ".", call. = FALSE)
    }
    sid <- as.character(df[[sample_col]])
    aid <- as.character(df[[analyte_col]])
    dup <- duplicated(paste(sid, aid, sep = "\r"))
    if (any(dup)) stop(sum(dup), " duplicated sample x analyte rows in long data.", call. = FALSE)
    s_ids <- unique(sid)
    a_ids <- unique(aid)
    m <- matrix(NA_real_, length(a_ids), length(s_ids), dimnames = list(a_ids, s_ids))
    m[cbind(match(aid, a_ids), match(sid, s_ids))] <- as.numeric(df[[value_col]])
    mcols <- setdiff(nm, c(analyte_col, value_col))
    smeta <- df[!duplicated(sid), mcols, drop = FALSE]
    # keep only per-sample constant metadata
    smeta <- smeta[, vapply(mcols, function(cc) all(tapply(df[[cc]], sid, function(v) length(unique(v)) <= 1)), TRUE), drop = FALSE]
    smeta <- .rename_col(smeta, sample_col, "sample_id")
    if (!is.null(group_col) && group_col %in% names(smeta)) smeta <- .rename_col(smeta, group_col, "group")
    smeta$sample_id <- as.character(smeta$sample_id)
  } else if (format == "wide") {
    if (is.null(sample_col)) stop("Samples-as-rows data needs sample_col.", call. = FALSE)
    is_num <- vapply(df, is.numeric, TRUE)
    mcols <- unique(c(sample_col, group_col, meta_cols, nm[!is_num]))
    acols <- setdiff(nm, mcols)
    if (!length(acols)) stop("No numeric analyte columns found.", call. = FALSE)
    m <- t(as.matrix(df[, acols, drop = FALSE]))
    colnames(m) <- as.character(df[[sample_col]])
    smeta <- df[, mcols, drop = FALSE]
    smeta <- .rename_col(smeta, sample_col, "sample_id")
    if (!is.null(group_col)) smeta <- .rename_col(smeta, group_col, "group")
    smeta$sample_id <- as.character(smeta$sample_id)
  } else {
    a_ids <- as.character(df[[1]])
    vals <- df[, -1, drop = FALSE]
    if (is.null(groups) && is.null(samples) && .first_row_is_labels(vals)) {
      groups <- as.character(unlist(vals[1, ]))
      vals <- vals[-1, , drop = FALSE]
      a_ids <- a_ids[-1]
      message("Using the first row as group labels.")
    }
    vals[] <- lapply(vals, function(v) suppressWarnings(as.numeric(as.character(v))))
    m <- as.matrix(vals)
    rownames(m) <- a_ids
    smeta <- data.frame(sample_id = colnames(m), stringsAsFactors = FALSE)
    if (!is.null(groups)) {
      if (length(groups) != ncol(m)) stop("groups must have one label per sample column (", ncol(m), ").", call. = FALSE)
      smeta$group <- as.character(groups)
    }
  }

  if (!is.null(samples)) {
    samples <- as.data.frame(samples, stringsAsFactors = FALSE)
    if (!"sample_id" %in% names(samples)) stop("samples needs a sample_id column.", call. = FALSE)
    if (!is.null(group_col) && group_col %in% names(samples)) samples <- .rename_col(samples, group_col, "group")
    smeta <- merge(smeta[, setdiff(names(smeta), setdiff(names(samples), "sample_id")), drop = FALSE],
                   samples, by = "sample_id", all.x = TRUE, sort = FALSE)
    smeta <- smeta[match(colnames(m), smeta$sample_id), , drop = FALSE]
  }
  if (anyDuplicated(rownames(m))) {
    stop("Analyte names must be unique; duplicated: ",
         paste(utils::head(unique(rownames(m)[duplicated(rownames(m))]), 5), collapse = ", "), call. = FALSE)
  }
  x <- new_arrayset(m, smeta, data.frame(analyte_id = rownames(m), stringsAsFactors = FALSE),
                    meta = list(source = "data frame"))
  if (layer != "raw") {
    x$layers[[layer]] <- x$layers$raw
  }
  .add_log(x, "as_arrayset", list(format = format, layer = layer))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

.first_present <- function(nm, candidates) {
  hit <- candidates[candidates %in% nm]
  if (length(hit)) hit[1] else NULL
}

.rename_col <- function(df, from, to) {
  if (from == to) return(df)
  df[[to]] <- NULL
  names(df)[names(df) == from] <- to
  df
}

.first_row_is_labels <- function(vals) {
  if (nrow(vals) < 2) return(FALSE)
  r1raw <- as.character(unlist(vals[1, ]))
  r1 <- suppressWarnings(as.numeric(r1raw))
  r2 <- suppressWarnings(as.numeric(as.character(unlist(vals[2, ]))))
  all(!is.na(r1raw) & is.na(r1)) && mean(!is.na(r2)) > 0.5
}
