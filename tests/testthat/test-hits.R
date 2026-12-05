hitdata <- function() {
  set.seed(10)
  m <- matrix(rlnorm(30 * 16, 5, 0.3), 30, 16,
              dimnames = list(paste0("P", 1:30), paste0("S", 1:16)))
  m["P1", 13:16] <- c(9000, 9500, 10000, 12000)  # 4 hits
  m["P2", 15:16] <- c(50000, 60000)              # 2 big hits
  m["P3", 16] <- 20000                           # 1 hit
  as_arrayset(m, groups = rep(c("HC", "APS1"), c(12, 4)))
}

test_that("detect.hits ranks by n_hits, then fold, then difference", {
  h <- suppressMessages(detect.hits(hitdata(), controls = "HC", fold_threshold = 10, diff_threshold = 2000))
  expect_equal(h$analyte, c("P1", "P2", "P3"))
  expect_equal(h$n_hits, c(4, 2, 1))
  expect_equal(h$rank, 1:3)
  expect_equal(colnames(attr(h, "hits"))[1:4], paste0("S", 13:16))
  expect_false(any(paste0("S", 13:16) %in% names(h)))
  hv <- suppressMessages(detect.hits(hitdata(), controls = "HC", diff_threshold = 2000, values = TRUE))
  expect_equal(names(hv)[(ncol(h) + 1):(ncol(h) + 4)], paste0("S", 13:16))
  all <- suppressMessages(detect.hits(hitdata(), controls = "HC", diff_threshold = 2000, hits_only = FALSE))
  expect_equal(nrow(all), 30)
})

test_that("detect.hits handles single controls, ties, NA and plain data frames", {
  m <- rbind(A = c(5, 5, 1000), B = c(NA, 3, 5000))
  colnames(m) <- c("C1", "C2", "X1")
  h <- suppressMessages(detect.hits(as_arrayset(m, groups = c("C", "C", "P")), controls = "C",
                                    control_stat = "mean_drop_max", diff_threshold = 100))
  expect_equal(h$reference[h$analyte == "A"], 5)
  expect_false(anyNA(h$median_fold))
  df <- data.frame(Sample = c("C1", "C2", "X1"), Group = c("C", "C", "P"), A = c(5, 5, 1000))
  h2 <- suppressMessages(detect.hits(df, controls = "C", diff_threshold = 100))
  expect_equal(h2$analyte, "A")
  expect_error(suppressMessages(detect.hits(df, controls = "nope")), "not found")
})

test_that("quant.hits uses only the control percentile by default", {
  x <- hitdata()
  h <- suppressMessages(quant.hits(x, controls = "HC", q = 0.95))
  thr <- apply(x$layers$raw[, 1:12], 1, quantile, 0.95)
  expect_equal(unname(h$threshold), unname(thr[h$analyte]))
  hm <- attr(h, "hits")
  ex <- x$layers$raw[h$analyte, 13:16]
  expect_equal(unname(hm[h$analyte, 1:4]), unname(ex > thr[h$analyte]))
  expect_true(is.numeric(attr(h, "control_fp_rate")))
  expect_warning(suppressMessages(quant.hits(x[, c(1:5, 13:16)], controls = "HC")), "Fewer than 10")
  strict <- suppressWarnings(suppressMessages(quant.hits(x, controls = "HC", min_fold = 5)))
  expect_equal(sort(strict$analyte), c("P1", "P2", "P3"))
})

test_that("denoise option runs on all detectors", {
  h <- suppressMessages(detect.hits(hitdata(), controls = "HC", diff_threshold = 2000, denoise = "control_mean_sd"))
  expect_equal(attr(h, "layer"), "denoised")
  expect_equal(h$analyte[1], "P1")
})

test_that("blank and bridge samples are not examined by default", {
  lx <- suppressMessages(read_luminex(luminex_long()))
  h <- suppressMessages(detect.hits(lx, controls = "HC", diff_threshold = 1000))
  expect_equal(unique(attr(h, "samples")$group), c("APS1", "HC"))
  expect_equal(h$analyte, "IFNW1")
})

test_that("isolate.hits is reproducible and leaves controls out", {
  skip_if_not_installed("isotree")
  x <- hitdata()
  a <- suppressMessages(isolate.hits(x, controls = "HC", seed = 3))
  b <- suppressMessages(isolate.hits(x, controls = "HC", seed = 3))
  expect_identical(a, b)
  expect_true("P2" %in% a$analyte)
  expect_false(any(attr(a, "samples")$group[seq_len(sum(attr(a, "samples")$group == "APS1"))] == "HC"))
  nc <- suppressMessages(isolate.hits(x, examine = "APS1"))
  expect_true(all(colnames(attr(nc, "hits")) %in% paste0("S", 13:16)))
  det <- suppressMessages(isolate.hits(x, controls = "HC", detailed = TRUE))
  expect_named(det, c("summary", "details"))
  expect_equal(nrow(det$details$P1), 16)
})

test_that("group_by picks any sample column as the grouping", {
  x <- hitdata()
  x$samples$cohort <- rep(c("HC", "Pat"), c(12, 4))
  x$samples$subgroup <- rep(c("HC", "Pat_a", "Pat_b"), c(12, 2, 2))
  x$samples$group <- "all"
  a <- suppressMessages(detect.hits(x, controls = "HC", group_by = "cohort", diff_threshold = 2000))
  expect_equal(a$analyte, c("P1", "P2", "P3"))
  b <- suppressMessages(detect.hits(x, controls = "HC", examine = "Pat_b", group_by = "subgroup",
                                    diff_threshold = 2000))
  expect_equal(colnames(attr(b, "hits"))[1:2], c("S15", "S16"))
  c2 <- suppressMessages(detect.hits(x, controls = "Pat_a", examine = "Pat_b", group_by = "subgroup",
                                     fold_threshold = 3, diff_threshold = 0))
  expect_true("P2" %in% c2$analyte)
  q <- suppressMessages(quant.hits(x, controls = "HC", group_by = "cohort",
                                   denoise = "control_mean_sd"))
  expect_equal(attr(q, "layer"), "denoised")
  expect_error(detect.hits(x, controls = "HC", group_by = "nope"), "not in samples")
  d <- suppressMessages(denoise(x, "control_quantile", controls = "HC", group_by = "cohort"))
  expect_equal(unique(d$samples$group), "all")
})

test_that("quant.hits reports the chance level", {
  h <- suppressMessages(quant.hits(hitdata(), controls = "HC", q = 0.95, hits_only = FALSE))
  expect_equal(unique(h$expected_by_chance), 0.2)
  p1 <- h$p_chance[h$analyte == "P1"]
  expect_equal(p1, pbinom(3, 4, 0.05, lower.tail = FALSE))
  expect_true(all(h$p_chance[h$n_hits == 0] == 1))
})
