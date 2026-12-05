#' Read Luminex (bead) data into an arrayset
#'
#' Takes the long instrument export (one row per well and bead) or a wide
#' table (one row per well, one column per bead), from a file or a data frame.
#' The values become the `raw` layer, so Luminex data goes through the same
#' correction, normalization, denoising and hit detection as array data.
#' Steps you don't need are skipped.
#'
#' * Sample IDs are made unique as `batch:sample_id` (e.g.
#'   `Assay 1:replicate_13`); the original ID is kept in `samples$sample`.
#' * Wells matching `blank_pattern` get type `"blank"` and wells matching
#'   `bridge_pattern` get type `"bridge"`; their group is set to `"blank"` /
#'   `"bridge"` when empty.
#' * The `Empty` bead is a blank analyte and `anti-human IgG` the reference.
#'
#' QC flags (long format): values whose `flag_col` is set and not in
#' `keep_flags` are flagged (`x$flags`) and handled by `flag_action`:
#' * `"low_median"` (default): bead median over unflagged wells / `flag_divisor`.
#'   Low enough not to become a hit, and keeps complete-data tools working.
#' * `"na"`: `NA`; hit functions skip them.
#' * `"median"`: bead median (reproduces the earlier script).
#' * `"keep"`: unchanged; the flag stays in `x$flags`.
#'
#' Bridge normalization then runs as
#' `normalize(x, method = "bridge", batch = c("assay", "quadrant"))`.
#'
#' @param file A `.csv`, `.tsv`, `.txt` or `.xlsx` file, or a data frame.
#' @param format `"auto"`, `"long"` or `"wide"`.
#' @param key Optional sample table joined on `sample_col` (original IDs).
#' @param sample_col Well/sample ID column.
#' @param batch Batch column (default `"assay"`); `NULL` if there is none.
#' @param group Group column (default `"cohort"`).
#' @param analyte_col,value_col Long format: bead name and value columns.
#' @param flag_col,keep_flags,flag_action,flag_divisor QC flag handling.
#' @param meta_cols Extra numeric per-well columns that are metadata, not
#'   beads (wide format). `quadrant`, `well`, `plate` and `row`/`col` are
#'   recognised automatically.
#' @param blank_pattern,bridge_pattern Regular expressions on the sample ID.
#' @param blank_analytes,reference Regular expressions for the blank bead(s)
#'   and the reference bead(s).
#' @return An arrayset with a `raw` layer.
#' @export
read_luminex <- function(file, format = c("auto", "long", "wide"), key = NULL,
                         sample_col = "sample_id", batch = "assay", group = "cohort",
                         analyte_col = "antigen_name", value_col = "mfi",
                         flag_col = "qc_flag", keep_flags = "low_higg",
                         flag_action = c("low_median", "na", "median", "keep"), flag_divisor = 5,
                         meta_cols = NULL, blank_pattern = "^blank", bridge_pattern = "^replicate",
                         blank_analytes = "^Empty$", reference = "^anti-human IgG$") {
  format <- match.arg(format)
  flag_action <- match.arg(flag_action)
  df <- if (is.data.frame(file)) as.data.frame(file, stringsAsFactors = FALSE) else .read_table_file(file)
  nm <- names(df)
  if (!sample_col %in% nm) stop("No '", sample_col, "' column; set sample_col.", call. = FALSE)
  if (!is.null(batch) && !all(batch %in% nm)) stop("Batch column(s) not found: ", paste(setdiff(batch, nm), collapse = ", "), call. = FALSE)
  if (!is.null(group) && !group %in% nm) group <- NULL
  if (format == "auto") format <- if (all(c(analyte_col, value_col) %in% nm)) "long" else "wide"

  orig <- as.character(df[[sample_col]])
  sid <- if (is.null(batch)) orig else paste(do.call(paste, c(lapply(batch, function(b) df[[b]]), sep = ":")), orig, sep = ":")
  flags <- NULL

  if (format == "long") {
    if (!analyte_col %in% nm && "bead_id" %in% nm) analyte_col <- "bead_id"
    aid <- as.character(df[[analyte_col]])
    s_ids <- unique(sid)
    a_ids <- unique(aid)
    if (anyDuplicated(paste(sid, aid))) stop("Duplicated well x bead rows.", call. = FALSE)
    cell <- cbind(match(aid, a_ids), match(sid, s_ids))
    m <- matrix(NA_real_, length(a_ids), length(s_ids), dimnames = list(a_ids, s_ids))
    m[cell] <- as.numeric(df[[value_col]])
    if (!is.null(flag_col) && flag_col %in% nm) {
      fv <- as.character(df[[flag_col]])
      is_fl <- !is.na(fv) & nzchar(trimws(fv)) & !fv %in% keep_flags
      flags <- matrix(FALSE, nrow(m), ncol(m), dimnames = dimnames(m))
      flags[cell[is_fl, , drop = FALSE]] <- TRUE
    }
    wcols <- setdiff(nm, c(analyte_col, value_col, flag_col, "bead_id", "antigen_name"))
    wells <- df[!duplicated(sid), wcols, drop = FALSE]
    wells <- wells[, vapply(wcols, function(cc) all(tapply(df[[cc]], sid, function(v) length(unique(v)) <= 1)), TRUE), drop = FALSE]
  } else {
    auto_meta <- nm[tolower(nm) %in% c("quadrant", "well", "plate", "row", "col", "column", "location", "dilution")]
    mcols <- unique(c(sample_col, batch, group, meta_cols, auto_meta, nm[!vapply(df, is.numeric, TRUE)]))
    acols <- setdiff(nm, mcols)
    m <- t(as.matrix(df[, acols, drop = FALSE]))
    storage.mode(m) <- "double"
    colnames(m) <- sid
    if (anyDuplicated(sid)) stop("Sample IDs are not unique within batch: ",
                                 paste(utils::head(unique(sid[duplicated(sid)]), 5), collapse = ", "), call. = FALSE)
    wells <- df[, mcols, drop = FALSE]
  }

  wells$sample <- if (sample_col %in% names(wells)) as.character(wells[[sample_col]]) else unique(orig)
  wells[[sample_col]] <- NULL
  wells$sample_id <- colnames(m)
  if (!is.null(group) && group %in% names(wells)) wells <- .rename_col(wells, group, "group")
  wells$type <- ifelse(grepl(blank_pattern, wells$sample, ignore.case = TRUE), "blank",
                ifelse(grepl(bridge_pattern, wells$sample, ignore.case = TRUE), "bridge", "sample"))
  if (is.null(wells$group)) wells$group <- NA_character_
  wells$group <- as.character(wells$group)
  wells$group[is.na(wells$group) & wells$type != "sample"] <- wells$type[is.na(wells$group) & wells$type != "sample"]
  if (!is.null(key)) {
    k <- if (is.character(key)) .read_table_file(key) else as.data.frame(key, stringsAsFactors = FALSE)
    kid <- .first_present(names(k), c("sample", sample_col, "Sample"))
    k <- .rename_col(k, kid, "sample")
    k <- k[!duplicated(k), , drop = FALSE]
    if (anyDuplicated(k$sample)) stop("Key lists samples twice with different values: ",
                                      paste(utils::head(unique(k$sample[duplicated(k$sample)]), 5), collapse = ", "), call. = FALSE)
    if (!is.null(k$group) || !is.null(k$Group)) {
      k <- .rename_col(k, if (is.null(k$group)) "Group" else "group", "key_group")
    }
    wells <- merge(wells, k, by = "sample", all.x = TRUE, sort = FALSE)
    if (!is.null(wells$key_group)) {
      wells$group <- ifelse(is.na(wells$key_group), wells$group, as.character(wells$key_group))
      wells$key_group <- NULL
    }
    wells <- wells[match(colnames(m), wells$sample_id), , drop = FALSE]
  }

  analytes <- data.frame(analyte_id = rownames(m), stringsAsFactors = FALSE)
  analytes$type <- ifelse(grepl(blank_analytes, analytes$analyte_id, ignore.case = TRUE), "blank",
                   ifelse(grepl(reference, analytes$analyte_id, ignore.case = TRUE), "reference", "analyte"))

  qcl <- list()
  if (!is.null(flags) && any(flags)) {
    med <- apply(ifelse(flags, NA, m), 1, stats::median, na.rm = TRUE)
    fi <- which(flags, arr.ind = TRUE)
    qcl$flags <- data.frame(sample_id = colnames(m)[fi[, 2]], analyte_id = rownames(m)[fi[, 1]],
                            original = m[fi], stringsAsFactors = FALSE)
    repl <- switch(flag_action, low_median = med[fi[, 1]] / flag_divisor, median = med[fi[, 1]],
                   na = NA_real_, keep = m[fi])
    m[fi] <- repl
    qcl$flags$value <- m[fi]
    message(nrow(fi), " flagged values (", flag_action, ").")
  }
  nb <- rowSums(!is.na(m))
  if (any(nb < ncol(m))) {
    qcl$missing <- data.frame(analyte_id = rownames(m), n_missing = ncol(m) - nb, row.names = NULL)[nb < ncol(m), ]
  }
  x <- new_arrayset(m, wells, analytes, flags = flags, qc = qcl,
                    meta = list(source = "luminex", layout = format, reference = reference, batch = batch))
  .add_log(x, "read_luminex", list(format = format, batch = batch, group = group,
                                   flag_action = flag_action, flag_divisor = flag_divisor))
}
