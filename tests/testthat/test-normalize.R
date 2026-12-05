mat <- function() {
  set.seed(1)
  m <- matrix(rlnorm(60, 6), 20, 3, dimnames = list(paste0("A", 1:20), c("S1", "S2", "S3")))
  m[, 2] <- m[, 2] * 3
  m
}

test_that("quantile gives identical distributions", {
  x <- suppressMessages(normalize(as_arrayset(mat()), "quantile"))
  n <- x$layers$normalized
  expect_equal(unname(sort(n[, 1])), unname(sort(n[, 2])))
})

test_that("median and total scale samples to a common level", {
  x <- suppressMessages(normalize(as_arrayset(mat()), "median"))
  med <- apply(x$layers$normalized, 2, median)
  expect_equal(unname(med[1]), unname(med[2]))
  expect_true("factor" %in% names(qc(x)$normalization))
  x <- suppressMessages(normalize(as_arrayset(mat()), "total"))
  expect_equal(unname(colSums(x$layers$normalized))[1], unname(colSums(x$layers$normalized))[3])
})

test_that("reference uses IgG analytes and errors without them", {
  m <- mat()
  rownames(m)[1] <- "anti-human IgG"
  x <- as_arrayset(m)
  expect_error(suppressMessages(normalize(x, "reference")), "No reference analytes")
  y <- suppressMessages(normalize(x, "reference", reference = "anti-human IgG"))
  r <- y$layers$normalized["anti-human IgG", ]
  expect_equal(unname(r[1]), unname(r[2]))
})

test_that("by = normalizes within strata, exclude leaves samples alone", {
  m <- cbind(mat(), S4 = mat()[, 1] * 10)
  x <- as_arrayset(m, samples = data.frame(sample_id = colnames(m), slide = c("a", "a", "b", "b")))
  y <- suppressMessages(normalize(x, "median", by = "slide"))
  expect_equal(unique(qc(y)$normalization$stratum), c("a", "b"))
  z <- suppressMessages(normalize(x, "median", exclude = "S4"))
  expect_equal(z$layers$normalized[, "S4"], m[, "S4"])
})

test_that("scaling options transform per analyte", {
  x <- as_arrayset(mat())
  l <- suppressMessages(normalize(x, "none", scale = "log2"))$layers$normalized
  expect_equal(l, log2(mat()))
  z <- suppressMessages(normalize(x, "none", scale = "zscore"))$layers$normalized
  expect_equal(unname(rowMeans(z)), rep(0, 20), tolerance = 1e-10)
  p <- suppressMessages(normalize(x, "none", scale = "percentile"))$layers$normalized
  expect_true(all(p > 0 & p <= 100))
  expect_error(normalize(x, "magic"), "should be one of")
})

test_that("bridge normalization reproduces the capped batch factor", {
  lx <- suppressMessages(read_luminex(luminex_long()))
  y <- suppressMessages(normalize(lx, "bridge", batch = c("assay", "quadrant"), cap = c(0.5, 2)))
  f <- qc(y)$normalization
  expect_equal(nrow(f), 4)
  # Assay 2 reads twice as high: target 1500, batch means 1000 / 2000
  expect_equal(f$factor[grepl("Assay 1", f$batch)], c(1.5, 1.5))
  expect_equal(f$factor[grepl("Assay 2", f$batch)], c(0.75, 0.75))
  ig <- y$layers$normalized["anti-human IgG", y$samples$type == "bridge"]
  expect_equal(unname(ig), rep(1500, 8))
  capped <- suppressMessages(normalize(lx, "bridge", batch = c("assay", "quadrant")))
  expect_true(all(qc(capped)$normalization$capped))
  expect_equal(range(qc(capped)$normalization$factor), c(0.8, 1.3))
})

test_that("qc_reference flags low-IgG samples without removing them", {
  m <- mat()
  rownames(m)[1] <- "anti-human IgG"
  m[1, ] <- c(1000, 1100, 50)
  x <- suppressMessages(qc_reference(as_arrayset(m), reference = "anti-human IgG"))
  expect_equal(qc(x)$reference$low, c(FALSE, FALSE, TRUE))
  expect_equal(ncol(x$layers$raw), 3)
})
