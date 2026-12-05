#' Figures for arraysets and hit results
#'
#' Five ggplot2 figures. Each takes an arrayset (or any data frame
#' [as_arrayset()] accepts) and, where it helps, a hit result from
#' [detect.hits()], [quant.hits()] or [isolate.hits()]. Each returns a ggplot
#' object, so you can add layers, change the theme, or save it with
#' `ggplot2::ggsave()`.
#'
#' * `plot_layers()`: distribution of values in each layer (raw, corrected,
#'   normalized...), as densities, histograms or per-sample boxplots.
#' * `plot_pca()`: samples on the first two principal components, coloured by
#'   any sample column.
#' * `plot_groups()`: values per group for chosen analytes, hits circled.
#' * `plot_hits()`: fold over controls (x) against difference from controls
#'   (y), both on log scales; strong hits sit top right.
#' * `plot_heatmap()`: analytes x samples, clustered or not, split by a
#'   sample column.
#'
#' Values are shown on a log10 scale by default (`log = TRUE`); values below
#' `pseudo` are drawn at `pseudo`. Needs the \pkg{ggplot2} package
#' (\pkg{ggrepel} is used for labels when installed).
#'
#' @name plots
NULL

utils::globalVariables(c("value", "layer", "sample_id", "colour_var", "PC1", "PC2",
                         "label", "xpos", "grp", "threshold", "fold", "diff", "analyte",
                         "hit", "ann", "shape_var"))

.need_ggplot <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Plots need the 'ggplot2' package: install.packages(\"ggplot2\")", call. = FALSE)
  }
}

.plot_set <- function(x, ...) {
  if (is_arrayset(x)) x else as_arrayset(x, ...)
}

.hit_summary <- function(hits) {
  if (is.null(hits)) return(NULL)
  if (is.list(hits) && !is.data.frame(hits) && !is.null(hits$summary)) hits <- hits$summary
  if (is.null(attr(hits, "hits"))) stop("hits must be a result of detect.hits(), quant.hits() or isolate.hits().", call. = FALSE)
  hits
}

.sample_var <- function(x, col, what = "column") {
  if (is.null(col)) return(NULL)
  if (!col %in% names(x$samples)) {
    stop(what, " '", col, "' not in samples. Columns: ", paste(names(x$samples), collapse = ", "), call. = FALSE)
  }
  as.character(x$samples[[col]])
}

.analyte_rows <- function(x, types) {
  if (is.null(types)) rep(TRUE, nrow(x$analytes)) else x$analytes$type %in% types
}

.fmt_layer <- function(l) tools::toTitleCase(l)

#' @rdname plots
#' @param x An arrayset, or a wide or long data frame (see [as_arrayset()]).
#' @param layers Layers to show (default all).
#' @param type `plot_layers()`: `"density"` (one line per sample),
#'   `"histogram"` (all values pooled) or `"box"` (one box per sample).
#' @param color_by Sample column to colour by (default `"group"`; `NULL` for
#'   none). In `plot_groups()` the default is no colour; use e.g. `"array"`
#'   to see slide effects.
#' @param types Analyte types to include (default real analytes only).
#' @param log Log10 scale for values.
#' @param pseudo Smallest value drawn on a log scale.
#' @param max_samples `type = "box"`: show at most this many samples.
#' @param ... Passed to [as_arrayset()] when `x` is a data frame.
#' @export
#' @examples
#' set.seed(1)
#' m <- matrix(rlnorm(600, 6), 30, dimnames = list(paste0("P", 1:30), paste0("S", 1:20)))
#' m["P1", 19:20] <- 2e4
#' x <- as_arrayset(m, groups = rep(c("ctrl", "case"), c(14, 6)))
#' x <- normalize(x)
#' h <- detect.hits(x, controls = "ctrl", fold_threshold = 5, diff_threshold = 1000)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_layers(x)
#'   plot_pca(x)
#'   plot_groups(x, hits = h)
#'   plot_hits(x, h)
#'   plot_heatmap(x, hits = h)
#' }
plot_layers <- function(x, layers = NULL, type = c("density", "histogram", "box"),
                        color_by = "group", types = "analyte", log = TRUE, pseudo = 1,
                        max_samples = 80, ...) {
  .need_ggplot()
  x <- .plot_set(x, ...)
  type <- match.arg(type)
  layers <- layers %||% names(x$layers)
  bad <- setdiff(layers, names(x$layers))
  if (length(bad)) stop("Layer(s) not in this arrayset: ", paste(bad, collapse = ", "), call. = FALSE)
  keep <- .analyte_rows(x, types)
  sj <- seq_len(nrow(x$samples))
  if (type == "box" && length(sj) > max_samples) sj <- unique(round(seq(1, length(sj), length.out = max_samples)))
  cv <- .sample_var(x, color_by, "color_by")
  d <- do.call(rbind, lapply(layers, function(l) {
    m <- x$layers[[l]][keep, sj, drop = FALSE]
    data.frame(layer = .fmt_layer(l), sample_id = rep(colnames(m), each = nrow(m)),
               colour_var = if (is.null(cv)) "all" else rep(cv[sj], each = nrow(m)),
               value = as.vector(m), stringsAsFactors = FALSE)
  }))
  d <- d[!is.na(d$value), , drop = FALSE]
  d$layer <- factor(d$layer, levels = .fmt_layer(layers))
  d$sample_id <- factor(d$sample_id, levels = x$samples$sample_id[sj])
  if (log) d$value <- pmax(d$value, pseudo)
  vscale <- if (log) ggplot2::scale_x_log10() else ggplot2::scale_x_continuous()
  lab <- if (log) "Value (log10 scale)" else "Value"
  ttl <- paste0(sum(keep), " analytes x ", nrow(x$samples), " samples")
  p <- switch(type,
    density = ggplot2::ggplot(d, ggplot2::aes(value, group = sample_id, colour = colour_var)) +
      # fixed bandwidth on the log scale: values tied at a floor would
      # otherwise give a near-zero bandwidth and a spike that hides the rest
      ggplot2::geom_density(linewidth = 0.25, alpha = 0.6, bw = if (log) 0.08 else "nrd0") + vscale +
      ggplot2::facet_wrap(~layer, scales = "free") +
      ggplot2::labs(x = lab, y = "Density", colour = color_by, title = ttl),
    histogram = ggplot2::ggplot(d, ggplot2::aes(value, fill = colour_var)) +
      ggplot2::geom_histogram(bins = 60, position = "stack") + vscale +
      ggplot2::facet_wrap(~layer, scales = "free") +
      ggplot2::labs(x = lab, y = "Count", fill = color_by, title = ttl),
    box = ggplot2::ggplot(d, ggplot2::aes(sample_id, value, fill = colour_var)) +
      ggplot2::geom_boxplot(outlier.shape = NA, linewidth = 0.2) +
      (if (log) ggplot2::scale_y_log10() else ggplot2::scale_y_continuous()) +
      ggplot2::facet_wrap(~layer, ncol = 1, scales = "free_y") +
      ggplot2::labs(x = NULL, y = sub("x", "y", lab), fill = color_by,
                    title = paste0(ttl, if (length(sj) < nrow(x$samples)) paste0(" (", length(sj), " shown)"))))
  p <- p + ggplot2::theme_bw()
  if (type == "box") p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  if (is.null(color_by)) p <- p + ggplot2::guides(colour = "none", fill = "none")
  p
}

#' @rdname plots
#' @param layer Layer to plot (default the last one, or the layer the hits
#'   were found in).
#' @param shape_by Sample column for point shapes.
#' @param label Label points with sample IDs (`TRUE`), or give a sample
#'   column to label with.
#' @param scale `plot_pca()`: scale analytes to unit variance first.
#' @param pcs Which two components to show.
#' @export
plot_pca <- function(x, layer = NULL, color_by = "group", shape_by = NULL, label = FALSE,
                     types = "analyte", log = TRUE, pseudo = 1, scale = TRUE, pcs = c(1, 2), ...) {
  .need_ggplot()
  x <- .plot_set(x, ...)
  layer <- layer %||% .last_layer(x)
  m <- .get_layer(x, layer)[.analyte_rows(x, types), , drop = FALSE]
  if (log) m <- log10(pmax(m, pseudo))
  ok <- rowSums(is.na(m)) == 0
  m <- m[ok, , drop = FALSE]
  m <- m[apply(m, 1, stats::var) > 0, , drop = FALSE]
  if (nrow(m) < 2 || ncol(m) < 3) stop("Need at least 2 analytes without missing values and 3 samples.", call. = FALSE)
  pc <- stats::prcomp(t(m), center = TRUE, scale. = scale)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  d <- data.frame(sample_id = colnames(m), PC1 = pc$x[, pcs[1]], PC2 = pc$x[, pcs[2]],
                  colour_var = .sample_var(x, color_by, "color_by") %||% "all", stringsAsFactors = FALSE)
  if (!is.null(shape_by)) d$shape_var <- .sample_var(x, shape_by, "shape_by")
  aes_pt <- if (is.null(shape_by)) ggplot2::aes(PC1, PC2, colour = colour_var) else
    ggplot2::aes(PC1, PC2, colour = colour_var, shape = shape_var)
  p <- ggplot2::ggplot(d) + ggplot2::geom_point(aes_pt, size = 2.2, alpha = 0.85) +
    ggplot2::labs(x = paste0("PC", pcs[1], " (", ve[pcs[1]], "%)"), y = paste0("PC", pcs[2], " (", ve[pcs[2]], "%)"),
                  colour = color_by, shape = shape_by,
                  title = paste0("PCA, ", layer, " layer (", nrow(m), " analytes", if (log) ", log10" else "", ")")) +
    ggplot2::theme_bw()
  if (is.null(color_by)) p <- p + ggplot2::guides(colour = "none")
  if (!isFALSE(label)) {
    d$label <- if (isTRUE(label)) d$sample_id else .sample_var(x, label, "label")
    p <- p + .text_layer(d, ggplot2::aes(PC1, PC2, label = label))
  }
  p
}

.text_layer <- function(d, mapping, size = 2.6) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(data = d, mapping = mapping, size = size, max.overlaps = 30,
                             min.segment.length = 0, seed = 1)
  } else {
    ggplot2::geom_text(data = d, mapping = mapping, size = size, vjust = -0.6, check_overlap = TRUE)
  }
}

# Per-analyte line where a sample becomes a hit, from the hit table.
.hit_cutoff <- function(hits) {
  pr <- attr(hits, "params")
  if (!is.null(hits$threshold)) return(hits$threshold)
  if (!is.null(hits$cutoff)) return(hits$cutoff)
  if (!is.null(hits$reference) && !is.null(pr$fold_threshold)) {
    return(pmax(pmax(hits$reference, 1) * pr$fold_threshold, hits$reference + pr$diff_threshold))
  }
  rep(NA_real_, nrow(hits))
}

#' @rdname plots
#' @param analytes Analyte IDs to show. Default: the top `top` analytes of
#'   `hits` (`plot_groups()`), or of `hits` / the most variable analytes
#'   (`plot_heatmap()`).
#' @param hits Optional hit result. Hits are circled (`plot_groups()`) or
#'   dotted (`plot_heatmap()`), and its layer, grouping and samples are used
#'   by default.
#' @param top Number of analytes to show when `analytes` is not given.
#' @param group_by Sample column on the x axis (default the grouping the
#'   hits were found with, else `"group"`).
#' @param show_cutoff `plot_groups()`: draw the hit cut-off of each analyte
#'   (control quantile for [quant.hits()], the fold/difference cut-off for
#'   [detect.hits()], the intensity cut-off for [isolate.hits()]).
#' @param ncol Number of facet columns.
#' @export
plot_groups <- function(x, analytes = NULL, hits = NULL, top = 9, layer = NULL, group_by = NULL,
                        color_by = NULL, log = TRUE, pseudo = 1, show_cutoff = TRUE, ncol = NULL, ...) {
  .need_ggplot()
  x <- .plot_set(x, ...)
  hits <- .hit_summary(hits)
  group_by <- group_by %||% attr(hits, "group_by") %||% "group"
  layer <- layer %||% attr(hits, "layer") %||% .last_layer(x)
  if (is.null(analytes)) {
    if (is.null(hits) || !nrow(hits)) stop("Give analytes, or a hit result with at least one hit.", call. = FALSE)
    analytes <- utils::head(hits$analyte, top)
  }
  miss <- setdiff(analytes, x$analytes$analyte_id)
  if (length(miss)) stop("Unknown analyte(s): ", paste(miss, collapse = ", "), call. = FALSE)
  g <- .sample_var(x, group_by, "group_by")
  sj <- which(!is.na(g))
  m <- .get_layer(x, layer)[analytes, sj, drop = FALSE]
  gf <- factor(g[sj])
  if (!is.null(hits)) {
    # put control groups first
    ctl <- unique(g[match(attr(hits, "control_ids"), x$samples$sample_id)])
    gf <- factor(g[sj], levels = c(intersect(ctl, levels(gf)), setdiff(levels(gf), ctl)))
  }
  set.seed(1)
  d <- data.frame(analyte = factor(rep(analytes, times = length(sj)), levels = analytes),
                  sample_id = rep(x$samples$sample_id[sj], each = length(analytes)),
                  grp = rep(gf, each = length(analytes)), value = as.vector(m),
                  stringsAsFactors = FALSE)
  d$xpos <- as.integer(d$grp) + stats::runif(nrow(d), -0.22, 0.22)
  if (!is.null(color_by)) d$colour_var <- rep(.sample_var(x, color_by, "color_by")[sj], each = length(analytes))
  hm <- attr(hits, "hits")
  d$hit <- FALSE
  if (!is.null(hm)) {
    ri <- match(as.character(d$analyte), rownames(hm))
    ci <- match(d$sample_id, colnames(hm))
    ok <- !is.na(ri) & !is.na(ci)
    d$hit[ok] <- hm[cbind(ri[ok], ci[ok])]
  }
  d <- d[!is.na(d$value), , drop = FALSE]
  if (log) d$value <- pmax(d$value, pseudo)
  pt <- if (is.null(color_by)) ggplot2::geom_point(ggplot2::aes(xpos, value), size = 1.4, alpha = 0.7, colour = "grey30") else
    ggplot2::geom_point(ggplot2::aes(xpos, value, colour = colour_var), size = 1.4, alpha = 0.8)
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_boxplot(ggplot2::aes(as.integer(grp), value, group = grp), outlier.shape = NA,
                          width = 0.6, fill = "grey92", colour = "grey55", linewidth = 0.3) +
    pt +
    ggplot2::scale_x_continuous(breaks = seq_along(levels(gf)), labels = levels(gf)) +
    ggplot2::facet_wrap(~analyte, scales = "free_y", ncol = ncol) +
    ggplot2::labs(x = group_by, y = paste0(.fmt_layer(layer), if (log) " (log10 scale)" else ""),
                  colour = color_by,
                  title = if (!is.null(hits)) "Values per group (hits circled)" else "Values per group") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                   panel.grid.minor = ggplot2::element_blank())
  if (log) p <- p + ggplot2::scale_y_log10()
  if (any(d$hit)) {
    p <- p + ggplot2::geom_point(data = d[d$hit, ], ggplot2::aes(xpos, value), shape = 21, size = 3,
                                 stroke = 0.9, colour = "#C0392B", fill = NA)
  }
  if (show_cutoff && !is.null(hits)) {
    cut <- data.frame(analyte = factor(hits$analyte, levels = analytes), threshold = .hit_cutoff(hits))
    cut <- cut[!is.na(cut$analyte) & !is.na(cut$threshold), , drop = FALSE]
    if (log) cut$threshold <- pmax(cut$threshold, pseudo)
    if (nrow(cut)) p <- p + ggplot2::geom_hline(data = cut, ggplot2::aes(yintercept = threshold),
                                                linetype = "dashed", colour = "#C0392B", linewidth = 0.35)
  }
  p
}

#' @rdname plots
#' @param controls `plot_hits()` without `hits`: control group label(s) in
#'   `group_by`.
#' @param fold_threshold,diff_threshold Threshold lines to draw. Default:
#'   the thresholds [detect.hits()] used, otherwise none.
#' @param n_labels Label this many of the strongest hits
#'   (analyte and sample).
#' @param label_by Sample column used in labels (default the sample ID).
#' @export
plot_hits <- function(x, hits = NULL, controls = NULL, layer = NULL, group_by = NULL,
                      fold_threshold = NULL, diff_threshold = NULL, n_labels = 15,
                      label_by = NULL, types = c("analyte", "control", "reference"), pseudo = 1, ...) {
  .need_ggplot()
  x <- .plot_set(x, ...)
  hits <- .hit_summary(hits)
  group_by <- group_by %||% attr(hits, "group_by") %||% "group"
  layer <- layer %||% attr(hits, "layer") %||% .last_layer(x)
  g <- .sample_var(x, group_by, "group_by")
  if (!is.null(hits)) {
    cid <- attr(hits, "control_ids")
    hm <- attr(hits, "hits")
    eid <- setdiff(colnames(hm), cid)
  } else {
    if (is.null(controls)) stop("Give hits, or controls (group labels in '", group_by, "').", call. = FALSE)
    cid <- x$samples$sample_id[g %in% controls]
    eid <- x$samples$sample_id[!is.na(g) & !g %in% controls & x$samples$type == "sample"]
    hm <- NULL
  }
  if (!length(cid)) stop("No control samples.", call. = FALSE)
  pr <- attr(hits, "params")
  fold_threshold <- fold_threshold %||% pr$fold_threshold
  diff_threshold <- diff_threshold %||% pr$diff_threshold
  if (!is.null(attr(hits, "fold"))) {
    fold <- attr(hits, "fold")
    dif <- attr(hits, "diff")
    sub <- "Fold and difference against the detect.hits() control reference."
  } else {
    m <- .get_layer(x, layer)
    m <- m[.analyte_rows(x, types), , drop = FALSE]
    if (!is.null(hm)) m <- m[rownames(m) %in% rownames(hm), , drop = FALSE]
    ref <- apply(m[, cid, drop = FALSE], 1, stats::median, na.rm = TRUE)
    em <- m[, eid, drop = FALSE]
    fold <- em / pmax(ref, pseudo)
    dif <- em - ref
    sub <- "Fold and difference against the control median."
  }
  d <- data.frame(analyte = rep(rownames(fold), times = ncol(fold)),
                  sample_id = rep(colnames(fold), each = nrow(fold)),
                  fold = as.vector(fold), diff = as.vector(dif), stringsAsFactors = FALSE)
  d$hit <- FALSE
  if (!is.null(hm)) {
    ri <- match(d$analyte, rownames(hm))
    ci <- match(d$sample_id, colnames(hm))
    ok <- !is.na(ri) & !is.na(ci)
    d$hit[ok] <- hm[cbind(ri[ok], ci[ok])]
  }
  d$grp <- g[match(d$sample_id, x$samples$sample_id)]
  n_all <- sum(!is.na(d$fold))
  d <- d[!is.na(d$fold) & !is.na(d$diff) & d$fold > 1 & d$diff > 0, , drop = FALSE]
  sub <- paste0(sub, " Showing the ", nrow(d), " of ", n_all,
                " sample x analyte values above the control reference.")
  lab_id <- if (is.null(label_by)) d$sample_id else .sample_var(x, label_by, "label_by")[match(d$sample_id, x$samples$sample_id)]
  d$label <- paste0(d$analyte, " (", lab_id, ")")
  d$strength <- log10(d$fold) * log10(pmax(d$diff, 1))
  pool <- if (any(d$hit)) d[d$hit, ] else d
  lab <- utils::head(pool[order(-pool$strength), ], n_labels)
  p <- ggplot2::ggplot(d, ggplot2::aes(fold, diff)) +
    ggplot2::geom_point(data = d[!d$hit, ], colour = "grey70", size = 0.8, alpha = 0.5)
  if (any(d$hit)) {
    p <- p + ggplot2::geom_point(data = d[d$hit, ], ggplot2::aes(colour = grp), size = 2, alpha = 0.9)
  }
  if (!is.null(fold_threshold)) p <- p + ggplot2::geom_vline(xintercept = fold_threshold, linetype = "dashed", colour = "grey30")
  if (!is.null(diff_threshold) && diff_threshold > 0) p <- p + ggplot2::geom_hline(yintercept = diff_threshold, linetype = "dashed", colour = "grey30")
  if (n_labels > 0 && nrow(lab)) p <- p + .text_layer(lab, ggplot2::aes(fold, diff, label = label))
  p + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Fold over controls (log10 scale)", y = "Difference from controls (log10 scale)",
                  colour = paste0("Hit (", group_by, ")"),
                  title = paste0("Hits: fold vs difference, ", layer, " layer"), subtitle = sub) +
    ggplot2::theme_bw() + ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8))
}

#' @rdname plots
#' @param samples Sample IDs to show. Default: the samples the hits were
#'   tested on, or all samples with a value in `annotate_by`.
#' @param annotate_by Sample column that splits the columns into labelled
#'   panels (default the hit grouping, else `"group"`; `NULL` for one panel).
#' @param cluster_rows,cluster_cols Order analytes / samples by hierarchical
#'   clustering (samples are clustered within each panel). `FALSE` keeps the
#'   input order.
#' @param row_scale `"none"` (default) or `"row"` to show each analyte as
#'   z-scores, which shows patterns rather than intensity.
#' @param show_sample_names Print sample IDs under the columns (default when
#'   there are 60 or fewer).
#' @export
plot_heatmap <- function(x, hits = NULL, analytes = NULL, top = 40, samples = NULL, layer = NULL,
                         annotate_by = NULL, cluster_rows = TRUE, cluster_cols = TRUE,
                         row_scale = c("none", "row"), log = TRUE, pseudo = 1, types = "analyte",
                         show_sample_names = NULL, ...) {
  .need_ggplot()
  x <- .plot_set(x, ...)
  row_scale <- match.arg(row_scale)
  hits <- .hit_summary(hits)
  layer <- layer %||% attr(hits, "layer") %||% .last_layer(x)
  annotate_by <- if (missing(annotate_by)) attr(hits, "group_by") %||% "group" else annotate_by
  m <- .get_layer(x, layer)
  if (log) m <- log10(pmax(m, pseudo))
  if (is.null(analytes)) {
    if (!is.null(hits) && nrow(hits)) {
      analytes <- utils::head(hits$analyte, top)
    } else {
      cand <- m[.analyte_rows(x, types), , drop = FALSE]
      v <- apply(cand, 1, stats::sd, na.rm = TRUE)
      analytes <- utils::head(rownames(cand)[order(-v)], top)
    }
  }
  ann <- if (is.null(annotate_by)) rep("all", nrow(x$samples)) else .sample_var(x, annotate_by, "annotate_by")
  if (is.null(samples)) {
    samples <- if (!is.null(hits)) colnames(attr(hits, "hits")) else x$samples$sample_id[!is.na(ann)]
  }
  si <- match(samples, x$samples$sample_id)
  m <- m[analytes, si, drop = FALSE]
  if (row_scale == "row") {
    m <- t(scale(t(m)))
    m[is.na(m)] <- 0
  }
  ann <- ann[si]
  af <- factor(ann)
  if (!is.null(hits)) {
    ctl <- unique(ann[samples %in% attr(hits, "control_ids")])
    af <- factor(ann, levels = c(intersect(ctl, levels(af)), setdiff(levels(af), ctl)))
  }
  hc_order <- function(mm) {
    if (nrow(mm) < 3) return(seq_len(nrow(mm)))
    mm[is.na(mm)] <- 0
    stats::hclust(stats::dist(mm))$order
  }
  ro <- if (cluster_rows) hc_order(m) else seq_len(nrow(m))
  co <- unlist(lapply(levels(af), function(l) {
    j <- which(af == l)
    if (cluster_cols) j[hc_order(t(m[, j, drop = FALSE]))] else j
  }))
  d <- data.frame(analyte = factor(rep(rownames(m), times = ncol(m)), levels = rev(rownames(m)[ro])),
                  sample_id = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)[co]),
                  ann = rep(af, each = nrow(m)), value = as.vector(m), stringsAsFactors = FALSE)
  hm <- attr(hits, "hits")
  d$hit <- FALSE
  if (!is.null(hm)) {
    ri <- match(as.character(d$analyte), rownames(hm))
    ci <- match(as.character(d$sample_id), colnames(hm))
    ok <- !is.na(ri) & !is.na(ci)
    d$hit[ok] <- hm[cbind(ri[ok], ci[ok])]
  }
  show_sample_names <- show_sample_names %||% (ncol(m) <= 60)
  fill_lab <- if (row_scale == "row") "Row z-score" else if (log) "log10 value" else "Value"
  p <- ggplot2::ggplot(d, ggplot2::aes(sample_id, analyte, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(option = "magma", na.value = "grey85") +
    ggplot2::facet_grid(~ann, scales = "free_x", space = "free_x") +
    ggplot2::labs(x = NULL, y = NULL, fill = fill_lab,
                  title = paste0(length(analytes), " analytes, ", layer, " layer",
                                 if (any(d$hit)) " (dots = hits)" else "")) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.spacing.x = ggplot2::unit(2, "pt"),
                   strip.background = ggplot2::element_rect(fill = "grey90", colour = NA),
                   axis.text.x = if (show_sample_names) ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5) else ggplot2::element_blank())
  if (any(d$hit)) p <- p + ggplot2::geom_point(data = d[d$hit, ], size = 0.7, colour = "white")
  p
}
