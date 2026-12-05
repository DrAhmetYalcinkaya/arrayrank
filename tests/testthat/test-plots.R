plot_fixture <- function() {
  set.seed(1)
  m <- matrix(rlnorm(600, 6), 30, dimnames = list(paste0("P", 1:30), paste0("S", 1:20)))
  m["P1", 19:20] <- 2e4
  x <- as_arrayset(m, groups = rep(c("ctrl", "case"), c(14, 6)))
  x$samples$slide <- rep(c("A", "B"), 10)
  x <- suppressMessages(correct_low(x))
  suppressMessages(normalize(x))
}

test_that("all plots build on an arrayset with and without hits", {
  skip_if_not_installed("ggplot2")
  x <- plot_fixture()
  h <- suppressMessages(detect.hits(x, controls = "ctrl", fold_threshold = 5, diff_threshold = 1000))
  q <- suppressWarnings(suppressMessages(quant.hits(x, controls = "ctrl")))
  expect_equal(attr(h, "control_ids"), paste0("S", 1:14))
  expect_equal(attr(h, "group_by"), "group")
  ps <- list(
    plot_layers(x), plot_layers(x, type = "histogram"), plot_layers(x, type = "box", color_by = NULL),
    plot_pca(x, shape_by = "slide", label = TRUE),
    plot_groups(x, hits = h), plot_groups(x, analytes = c("P1", "P2"), color_by = "slide"),
    plot_groups(x, hits = q),
    plot_hits(x, h), plot_hits(x, q), plot_hits(x, controls = "ctrl", fold_threshold = 5),
    plot_heatmap(x, hits = h), plot_heatmap(x, top = 10, row_scale = "row", annotate_by = NULL, cluster_cols = FALSE)
  )
  for (p in ps) {
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
})

test_that("plot_groups marks the detected hits", {
  skip_if_not_installed("ggplot2")
  x <- plot_fixture()
  h <- suppressMessages(detect.hits(x, controls = "ctrl", fold_threshold = 5, diff_threshold = 1000))
  p <- plot_groups(x, hits = h)
  circled <- p$layers[[3]]$data
  expect_true(all(c("S19", "S20") %in% circled$sample_id[circled$analyte == "P1"]))
})

test_that("plots give clear errors", {
  skip_if_not_installed("ggplot2")
  x <- plot_fixture()
  expect_error(plot_groups(x), "Give analytes")
  expect_error(plot_hits(x), "controls")
  expect_error(plot_pca(x, color_by = "nope"), "not in samples")
})
