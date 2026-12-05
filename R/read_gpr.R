#' Read GenePix (.gpr) files into an arrayset
#'
#' Reads HuProt (one sample per slide) or chambered/segmented arrays (one
#' sample per block, 21 blocks per slide numbered left-to-right then
#' top-to-bottom), subtracts background, averages duplicate spots and matches
#' samples to a key file. Discordant duplicates, saturated spots and blank-spot
#' noise levels are stored in the QC part of the result.
#'
#' Sample IDs follow the existing key files: `Arr` plus the digits of the
#' file name for HuProt (`CDI9040157.gpr` -> `Arr9040157`), and
#' `Arr<digits>Block<NN>` for chambered arrays (`Arr9153698Block08`).
#'
#' Spot averaging:
#' * HuProt: spots are grouped by clone (the `JHU...` prefix of `ID`); other
#'   spots (controls, Buffer, ND, auto-antigens) by `Name`. Clones that share
#'   a name stay separate analytes labelled `NAME (JHU00260)`.
#' * Chambered/segmented: spots are grouped by `Name` within each block.
#'   A name printed under 2 to 5 different IDs keeps one analyte per ID,
#'   labelled `NAME (ID)`; names with more IDs (such as `EMPTY`) are averaged.
#'
#' @param path A folder, or a vector of `.gpr` files. If missing in an
#'   interactive session, a folder picker opens.
#' @param layout `"huprot"`, `"chambered"` or `"segmented"` (same as
#'   chambered).
#' @param key Optional key data frame (or path to an `.xlsx`/`.csv` file).
#'   See [check_key()].
#' @param key_id_col Column of `key` holding the sample IDs. Detected when
#'   `NULL`.
#' @param group_col Column of `key` holding the groups (default `"Group"`).
#' @param fg Foreground statistic: `"mean"` (default, as before) or
#'   `"median"`.
#' @param bg Background: `"subtract"` (local median background, default) or
#'   `"none"`.
#' @param channel `"635"` (red, default) or `"532"`; `"R"` and `"G"` work too.
#' @param flags `"keep"` (default) uses flagged spots (GenePix Flags < 0) like
#'   any other; `"na"` drops them before averaging.
#' @param reference Regular expression for the IgG reference analytes. The
#'   default depends on `layout`.
#' @param blank_names Names of blank spots. Default: `Buffer` and `ND` on
#'   HuProt, `EMPTY` on chambered arrays.
#' @param blank_q Quantile of each sample's blank spots stored as
#'   `samples$blank_level` for [denoise()] (default 0.95).
#' @param discordant_fold,discordant_abs Thresholds for discordant duplicate
#'   spots (ratio and absolute difference).
#' @param verbose Print each file as it is read, with timing (default
#'   `TRUE`). `FALSE` reads silently.
#' @return An arrayset with a `raw` layer.
#' @export
#' @examples
#' \dontrun{
#' x <- read_gpr("data/huprot", layout = "huprot", key = "key.xlsx")
#' x <- read_gpr(c("a.gpr", "b.gpr"), layout = "chambered", key = key, fg = "median")
#' }
read_gpr <- function(path, layout = c("huprot", "chambered", "segmented"),
                     key = NULL, key_id_col = NULL, group_col = "Group",
                     fg = c("mean", "median"), bg = c("subtract", "none"),
                     channel = "635", flags = c("keep", "na"),
                     reference = NULL, blank_names = NULL, blank_q = 0.95,
                     discordant_fold = 4, discordant_abs = 1000, verbose = TRUE) {
  layout <- match.arg(layout)
  if (layout == "segmented") layout <- "chambered"
  fg <- match.arg(fg)
  bg <- match.arg(bg)
  flags <- match.arg(flags)
  channel <- switch(as.character(channel), R = "635", G = "532", as.character(channel))
  if (!channel %in% c("635", "532")) stop("channel must be '635' or '532'.", call. = FALSE)
  files <- .gpr_files(path)
  reference <- reference %||% .default_reference(layout)
  blank_names <- blank_names %||% if (layout == "huprot") c("Buffer", "ND") else "EMPTY"

  fg_col <- paste0("F", channel, if (fg == "mean") " Mean" else " Median")
  bg_col <- paste0("B", channel, " Median")
  sat_col <- paste0("F", channel, " % Sat.")

  t0 <- Sys.time()
  if (verbose) message("Reading ", length(files), " .gpr file(s) (", layout, "):")
  spots <- lapply(seq_along(files), function(i) {
    f <- files[i]
    if (verbose) message(sprintf("  [%d/%d] %s", i, length(files), basename(f)))
    d <- read_gpr_table(f)
    need <- c("Block", "Name", "ID", fg_col)
    if (bg == "subtract") need <- c(need, bg_col)
    miss <- setdiff(need, names(d))
    if (length(miss)) stop(basename(f), " lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
    val <- d[[fg_col]] - if (bg == "subtract") d[[bg_col]] else 0
    fl <- if ("Flags" %in% names(d)) d$Flags < 0 else rep(FALSE, nrow(d))
    fl[is.na(fl)] <- FALSE
    data.frame(file = basename(f), array = .array_id(f), Block = d$Block,
               Column = d$Column %||% NA, Row = d$Row %||% NA,
               Name = trimws(as.character(d$Name)), ID = trimws(as.character(d$ID)),
               value = val, flagged = fl,
               sat = if (sat_col %in% names(d)) d[[sat_col]] else NA_real_,
               stringsAsFactors = FALSE)
  })
  spots <- do.call(rbind, spots)
  if (verbose) message("Averaging spots and matching the key...")
  if (anyDuplicated(unique(spots[, c("file", "array")])$array)) {
    stop("Two files give the same array ID (digits in the file name). Rename the files.", call. = FALSE)
  }
  spots$sample_id <- if (layout == "huprot") spots$array else
    sprintf("%sBlock%02d", spots$array, as.integer(spots$Block))

  if (layout == "huprot") {
    clone <- sub("\\..*$", "", spots$ID)
    is_clone <- grepl("^JHU\\d+$", clone)
    spots$akey <- ifelse(is_clone, clone, paste0("name:", spots$Name))
    spots$clone <- ifelse(is_clone, clone, NA_character_)
    spots$pair <- ifelse(is_clone,
                         paste(sub("R[0-9]+$", "", spots$ID),
                               ceiling(suppressWarnings(as.integer(sub("^.*R([0-9]+)$", "\\1", spots$ID))) / 2)),
                         NA_character_)
  } else {
    ids_per_name <- tapply(spots$ID, spots$Name, function(v) length(unique(v)))
    split_name <- spots$Name %in% names(ids_per_name)[ids_per_name > 1 & ids_per_name <= 5]
    spots$akey <- ifelse(split_name, paste0(spots$Name, "\r", spots$ID), paste0("name:", spots$Name))
    spots$clone <- ifelse(split_name, spots$ID, NA_character_)
    spots$pair <- ifelse(spots$Name %in% blank_names, NA_character_, spots$ID)
  }

  # analyte table
  a <- spots[!duplicated(spots$akey), c("akey", "Name", "clone", "ID", "Block", "Column")]
  shared <- a$Name[!is.na(a$clone)]
  shared <- unique(shared[duplicated(shared)])
  a$analyte_id <- ifelse(!is.na(a$clone) & a$Name %in% shared, paste0(a$Name, " (", a$clone, ")"), a$Name)
  # a clone-name colliding with a non-clone analyte name
  a$analyte_id <- make.unique(a$analyte_id, sep = ".")
  a$type <- ifelse(a$Name %in% blank_names, "blank",
            ifelse(grepl(reference, a$Name, perl = TRUE), "reference",
            ifelse(layout == "huprot" & grepl("^Control", a$ID), "control", "analyte")))
  n_spots <- table(spots$akey[spots$sample_id == spots$sample_id[1]])
  analytes <- data.frame(analyte_id = a$analyte_id, name = a$Name, type = a$type,
                         stringsAsFactors = FALSE)
  if (layout == "huprot") analytes$clone <- a$clone else analytes$spot_id <- ifelse(is.na(a$clone), NA, a$ID)
  analytes$n_spots <- as.integer(n_spots[a$akey])
  spots$analyte_id <- a$analyte_id[match(spots$akey, a$akey)]

  # averaging
  v <- spots$value
  if (flags == "na") v[spots$flagged] <- NA
  s_ids <- unique(spots$sample_id)
  ai <- match(spots$analyte_id, analytes$analyte_id)
  si <- match(spots$sample_id, s_ids)
  cell <- (si - 1L) * nrow(analytes) + ai
  sums <- tapply(v, cell, sum, na.rm = TRUE)
  cnts <- tapply(!is.na(v), cell, sum)
  m <- matrix(NA_real_, nrow(analytes), length(s_ids), dimnames = list(analytes$analyte_id, s_ids))
  ok <- cnts > 0
  m[as.integer(names(sums))[ok]] <- (sums / cnts)[ok]

  # samples
  smp <- unique(spots[, c("sample_id", "file", "array", "Block")])
  smp <- smp[match(s_ids, smp$sample_id), ]
  names(smp)[names(smp) == "Block"] <- "block"
  if (layout == "huprot") smp$block <- NULL
  bl <- spots[spots$Name %in% blank_names & !(flags == "na" & spots$flagged), ]
  smp$blank_level <- if (nrow(bl)) as.numeric(tapply(bl$value, factor(bl$sample_id, s_ids), stats::quantile,
                                                     probs = blank_q, na.rm = TRUE, names = FALSE)) else NA_real_

  # QC
  qcl <- list()
  qcl$discordant <- .discordant(spots, discordant_fold, discordant_abs)
  qcl$flagged_spots <- as.data.frame(table(sample_id = factor(spots$sample_id[spots$flagged], s_ids)),
                                     responseName = "n_flagged", stringsAsFactors = FALSE)
  sat <- spots[!is.na(spots$sat) & spots$sat > 0, c("sample_id", "analyte_id", "Block", "Column", "Row", "value", "sat")]
  names(sat)[names(sat) == "sat"] <- "pct_saturated"
  qcl$saturated <- sat
  if (layout == "chambered") qcl$block_medians <- data.frame(sample_id = s_ids,
                                                            median = apply(m, 2, stats::median, na.rm = TRUE))

  # key
  smp$group <- NA_character_
  if (!is.null(key)) {
    k <- check_key(key, sample_ids = s_ids, id_col = key_id_col)
    k_extra <- setdiff(names(k), "sample_id")
    gc <- if (is.null(group_col)) NULL else k_extra[tolower(k_extra) == tolower(group_col)][1]
    if (!is.null(gc) && !is.na(gc)) {
      k <- .rename_col(k, gc, "group")
    } else if (!is.null(group_col)) {
      warning("Key has no '", group_col, "' column; groups are empty. Set group_col.", call. = FALSE)
    }
    smp$group <- NULL
    if (is.null(k$group)) k$group <- NA_character_
    smp <- merge(smp, k, by = "sample_id", all.x = TRUE, sort = FALSE)
    smp <- smp[match(s_ids, smp$sample_id), ]
  }
  smp$type <- ifelse(!is.na(smp$group) & tolower(smp$group) %in% c("buffer", "blank"), "blank", "sample")

  x <- new_arrayset(m, smp, analytes, qc = qcl,
                    meta = list(source = "gpr", layout = layout, reference = reference,
                                files = unique(spots$file)))
  if (verbose) message(sprintf("Done: %d analytes x %d samples in %.1f s.", nrow(analytes), length(s_ids),
                               as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (flags == "keep" && any(spots$flagged)) {
    message(sum(spots$flagged), " flagged spots kept as values (use flags = \"na\" to drop them).")
  }
  if (nrow(qcl$discordant)) message(nrow(qcl$discordant), " discordant duplicate pairs; see qc(x)$discordant.")
  .add_log(x, "read_gpr", list(layout = layout, files = basename(files), fg = fg, bg = bg,
                               channel = channel, flags = flags, blank_q = blank_q))
}

.default_reference <- function(layout) {
  switch(layout,
         huprot = "^Anti-human IgG [0-9.]+ ?ng/ul$",
         chambered = "^goatanti-HuIgG$",
         luminex = "^anti-human IgG$",
         "^$")
}

.gpr_files <- function(path) {
  if (missing(path) || is.null(path)) {
    if (!interactive()) stop("path is required in non-interactive sessions.", call. = FALSE)
    path <- if (.Platform$OS.type == "windows") utils::choose.dir() else tcltk::tk_choose.dir()
    if (is.na(path) || path == "") stop("No folder selected.", call. = FALSE)
  }
  files <- unlist(lapply(path, function(p) {
    if (dir.exists(p)) list.files(p, pattern = "\\.gpr$", full.names = TRUE, ignore.case = TRUE) else p
  }))
  miss <- files[!file.exists(files)]
  if (length(miss)) stop("File(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!length(files)) stop("No .gpr files found in ", paste(path, collapse = ", "), call. = FALSE)
  sort(files)
}

.array_id <- function(f) {
  stem <- tools::file_path_sans_ext(basename(f))
  digits <- gsub("[^0-9]", "", stem)
  if (nzchar(digits)) paste0("Arr", digits) else stem
}

#' Read the data table of one GPR file
#'
#' Finds the `"Block"` header line, so files with any number of header lines
#' (including multi-line `ImageFiles=` entries) are read correctly.
#'
#' @param file Path to a `.gpr` file.
#' @return A data frame with the GenePix columns.
#' @export
read_gpr_table <- function(file) {
  con <- file(file, encoding = "latin1")
  on.exit(close(con))
  head_lines <- readLines(con, n = 500, warn = FALSE)
  hl <- grep('^"?Block"?\t', head_lines)
  if (!length(hl)) stop(basename(file), " has no 'Block' header line; is it a GPR file?", call. = FALSE)
  utils::read.delim(file, skip = hl[1] - 1, check.names = FALSE, quote = "\"",
                    comment.char = "", fileEncoding = "latin1", stringsAsFactors = FALSE)
}

.discordant <- function(spots, fold, abs_thr) {
  d <- spots[!is.na(spots$pair), c("sample_id", "analyte_id", "Block", "pair", "value")]
  key <- paste(d$sample_id, d$Block, d$pair, sep = "\r")
  n <- stats::ave(seq_along(key), key, FUN = length)
  d <- d[n == 2, ]
  key <- key[n == 2]
  o <- order(key)
  d <- d[o, ]
  first <- seq(1, nrow(d), by = 2)
  v1 <- pmax(d$value[first], 0)
  v2 <- pmax(d$value[first + 1], 0)
  mn <- (v1 + v2) / 2
  ratio <- ifelse(pmin(v1, v2) <= 0.001, Inf, pmax(v1, v2) / pmin(v1, v2))
  diff <- abs(v1 - v2)
  flag <- ratio > fold & diff > mn * 0.25 & diff > abs_thr & mn > 250
  flag[is.na(flag)] <- FALSE
  out <- data.frame(sample_id = d$sample_id[first], analyte_id = d$analyte_id[first],
                    block = d$Block[first], dup1 = v1, dup2 = v2, dup_mean = mn,
                    ratio = round(ratio, 2), abs_diff = diff, stringsAsFactors = FALSE)[flag, ]
  rownames(out) <- NULL
  out
}

#' Check and clean a key file
#'
#' Runs inside every importer and can be called on its own. It
#' * drops unnamed extra columns (such as `...4` from Excel),
#' * pads block numbers (`Block1` -> `Block01`),
#' * drops exact duplicate rows,
#' * stops when an imported sample is listed twice with different values,
#'   and warns about such conflicts for samples that are not imported,
#' * warns about imported samples missing from the key and about missing
#'   blocks on imported chambered slides.
#'
#' The ID column is `id_col`, or the first of `sample_id`, `Formatted_ID`,
#' `Array`. A key with `file`/`array` and `block` columns also works.
#'
#' @param key A data frame or a path to an `.xlsx`, `.csv` or `.tsv` file.
#' @param sample_ids Optional IDs of the imported samples.
#' @param id_col Name of the ID column.
#' @return The cleaned key with a `sample_id` column first.
#' @export
check_key <- function(key, sample_ids = NULL, id_col = NULL) {
  if (is.character(key) && length(key) == 1) key <- .read_table_file(key)
  key <- as.data.frame(key, stringsAsFactors = FALSE, check.names = FALSE)
  unnamed <- grepl("^\\.\\.\\.[0-9]+$|^$|^X[0-9]*$|^Unnamed", names(key))
  if (any(unnamed)) key <- key[, !unnamed, drop = FALSE]
  key <- key[rowSums(!is.na(key) & key != "") > 0, , drop = FALSE]
  nm <- names(key)
  id_col <- id_col %||% .first_present(nm, c("sample_id", "Formatted_ID", "Array", "array"))
  blk_col <- .first_present(nm, c("block", "Block"))
  if (is.null(id_col)) stop("Can't find the key's ID column; set key_id_col.", call. = FALSE)
  ids <- trimws(as.character(key[[id_col]]))
  if (!is.null(blk_col) && !grepl("Block", ids[1], ignore.case = TRUE)) {
    arr <- ids
    if (!grepl("^Arr", arr[1])) arr <- paste0("Arr", gsub("[^0-9]", "", arr))
    ids <- sprintf("%sBlock%02d", arr, as.integer(key[[blk_col]]))
  }
  unpadded <- grepl("Block[0-9]$", ids, ignore.case = TRUE)
  if (any(unpadded)) {
    warning(sum(unpadded), " key ID(s) with unpadded block numbers (e.g. ", ids[unpadded][1], "); padded to two digits.", call. = FALSE)
  }
  ids <- sub("(?i)Block([0-9])$", "Block0\\1", ids, perl = TRUE)
  ids <- sub("(?i)block", "Block", ids, perl = TRUE)
  key[[id_col]] <- NULL
  key <- cbind(sample_id = ids, key, stringsAsFactors = FALSE)

  exact <- duplicated(key)
  if (any(exact)) {
    message("Key: dropped ", sum(exact), " exact duplicate row(s).")
    key <- key[!exact, , drop = FALSE]
  }
  conflict <- unique(key$sample_id[duplicated(key$sample_id)])
  if (length(conflict)) {
    hit <- if (is.null(sample_ids)) conflict else intersect(conflict, sample_ids)
    other <- setdiff(conflict, hit)
    if (length(other)) warning("Key lists ", length(other), " ID(s) twice with different values (not imported): ",
                               paste(utils::head(other, 5), collapse = ", "), call. = FALSE)
    if (length(hit)) stop("Key lists these imported samples twice with different values: ",
                          paste(utils::head(hit, 10), collapse = ", "), call. = FALSE)
  }
  if (!is.null(sample_ids)) {
    miss <- setdiff(sample_ids, key$sample_id)
    if (length(miss)) warning(length(miss), " sample(s) not in the key: ",
                              paste(utils::head(miss, 10), collapse = ", "), call. = FALSE)
    blocks <- grepl("Block[0-9]+$", sample_ids)
    if (any(blocks)) {
      arrays <- unique(sub("Block[0-9]+$", "", sample_ids[blocks]))
      kb <- key$sample_id[sub("Block[0-9]+$", "", key$sample_id) %in% arrays]
      n_per <- table(sub("Block[0-9]+$", "", kb))
      max_b <- max(as.integer(sub("^.*Block", "", sample_ids[blocks])))
      short <- names(n_per)[n_per < max_b]
      if (length(short)) warning("Key misses blocks for slide(s): ", paste(short, collapse = ", "), call. = FALSE)
    }
  }
  rownames(key) <- NULL
  key
}

.read_table_file <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls")) {
    as.data.frame(suppressMessages(readxl::read_excel(path)), stringsAsFactors = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  }
}
