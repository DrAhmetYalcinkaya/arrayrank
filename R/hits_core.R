# Shared plumbing for detect.hits(), quant.hits() and isolate.hits().

.hit_input <- function(x, layer, controls, examine, denoise, denoise_args,
                       analyte_types, sample_col, group_col, need_controls = TRUE,
                       group_by = "group", ...) {
  x <- as_arrayset(x, sample_col = sample_col, group_col = group_col, ...)
  x <- .use_grouping(x, group_by)
  if (!is.null(denoise)) {
    lay <- layer %||% utils::tail(setdiff(names(x$layers), "denoised"), 1)
    x <- do.call(get("denoise", mode = "function"), c(list(x = x, method = denoise, layer = lay, controls = controls), denoise_args))
    layer <- "denoised"
  }
  m <- .get_layer(x, layer)
  layer <- layer %||% .last_layer(x)
  g <- x$samples$group
  if (all(is.na(g))) stop("No labels in '", group_by, "'. Add them to the key, or pass groups/samples to as_arrayset().", call. = FALSE)
  if (need_controls || !is.null(controls)) {
    if (is.null(controls)) stop("controls is required.", call. = FALSE)
    miss <- setdiff(controls, g)
    if (length(miss)) stop("Control group(s) not found: ", paste(miss, collapse = ", "),
                           ". Groups: ", paste(unique(stats::na.omit(g)), collapse = ", "), call. = FALSE)
  }
  ci <- which(g %in% controls)
  if (is.null(examine)) {
    ei <- which(!is.na(g) & !g %in% controls & x$samples$type == "sample")
  } else {
    miss <- setdiff(examine, g)
    if (length(miss)) stop("Examined group(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)
    ei <- which(g %in% examine)
  }
  ei <- setdiff(ei, ci)
  if (!length(ei)) stop("No samples to examine.", call. = FALSE)
  keep <- if (is.null(analyte_types)) rep(TRUE, nrow(m)) else x$analytes$type %in% analyte_types
  glabel <- if (identical(group_by, "group") && !is.null(group_col)) group_col else group_by
  message("Grouping: ", glabel, ". Controls: ", if (length(ci)) paste0(paste(controls, collapse = ", "), " (", length(ci), ")") else "none",
          "; examined: ", paste(unique(g[ei]), collapse = ", "), " (", length(ei), "); ",
          sum(keep), " analytes; layer: ", layer, ".")
  list(x = x, m = m[keep, , drop = FALSE], ci = ci, ei = ei, layer = layer, groups = g,
       group_by = group_by %||% "group")
}

# Use any sample column as the grouping for this call: copies it into `group`
# so every step (controls, examine, denoise) sees it.
.use_grouping <- function(x, group_by) {
  if (is.null(group_by) || identical(group_by, "group")) return(x)
  if (!group_by %in% names(x$samples)) {
    stop("group_by column '", group_by, "' not in samples. Columns: ",
         paste(names(x$samples), collapse = ", "), call. = FALSE)
  }
  x$samples$group <- as.character(x$samples[[group_by]])
  bl <- x$samples$type != "sample" & is.na(x$samples$group)
  x$samples$group[bl] <- x$samples$type[bl]
  x
}

# median over hits, -Inf when none (sorts last)
.hit_median <- function(v, h) {
  out <- vapply(seq_len(nrow(v)), function(i) {
    s <- v[i, h[i, ] %in% TRUE]
    if (length(s)) stats::median(s) else NA_real_
  }, 0)
  out
}

.row_max_hits <- function(v, h) {
  v[!(h %in% TRUE)] <- NA
  out <- suppressWarnings(apply(v, 1, max, na.rm = TRUE))
  out[!is.finite(out)] <- NA
  out
}

.finish_hits <- function(inp, summary, hits, order_by, hits_only, extra_attrs = list(), values = FALSE) {
  m <- inp$m
  cols <- c(inp$ei, inp$ci)
  summary$rank <- NA_integer_
  o <- do.call(order, c(lapply(order_by, function(v) -v), list(na.last = TRUE)))
  summary <- summary[o, , drop = FALSE]
  summary$rank <- seq_len(nrow(summary))
  out <- summary
  if (values) out <- cbind(out, as.data.frame(m[summary$analyte, cols, drop = FALSE], check.names = FALSE))
  if (hits_only) out <- out[out$n_hits > 0, , drop = FALSE]
  rownames(out) <- NULL
  hm <- matrix(FALSE, nrow(m), length(cols), dimnames = list(rownames(m), colnames(m)[cols]))
  hm[, seq_along(inp$ei)] <- hits
  if (!is.null(extra_attrs$control_hits)) hm[, length(inp$ei) + seq_along(inp$ci)] <- extra_attrs$control_hits
  attr(out, "hits") <- hm
  attr(out, "layer") <- inp$layer
  attr(out, "samples") <- inp$x$samples[cols, , drop = FALSE]
  attr(out, "control_ids") <- inp$x$samples$sample_id[inp$ci]
  attr(out, "group_by") <- inp$group_by
  for (a in setdiff(names(extra_attrs), "control_hits")) attr(out, a) <- extra_attrs[[a]]
  message(sum(rowSums(hits) > 0), " analytes with at least one hit.")
  out
}

.hit_samples <- function(hits, ids) {
  vapply(seq_len(nrow(hits)), function(i) paste(ids[hits[i, ]], collapse = ", "), "")
}
