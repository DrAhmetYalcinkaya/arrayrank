# Runs on the lab's example files when ARRAYRANK_EXAMPLES points to a folder
# with huprot/, chambered_covr/, luminex/ and keys/ (not shipped: patient data).
ex <- Sys.getenv("ARRAYRANK_EXAMPLES")

test_that("HuProt example slides import", {
  skip_if(!nzchar(ex) || !dir.exists(file.path(ex, "huprot")))
  x <- suppressWarnings(suppressMessages(
    read_gpr(file.path(ex, "huprot"), layout = "huprot",
             key = file.path(ex, "keys", "Groups_vector_2025_ELLAandAHMET.xlsx"))))
  expect_gt(nrow(x$analytes), 20000)
  expect_equal(sum(x$analytes$type == "reference"), 4)
  expect_false(anyNA(x$samples$group))
  x <- suppressMessages(normalize(correct_low(x), "quantile"))
  expect_equal(layers(x), c("raw", "corrected", "normalized"))
})

test_that("CovR chambered slides import and run all detectors", {
  skip_if(!nzchar(ex) || !dir.exists(file.path(ex, "chambered_covr")))
  x <- suppressMessages(read_gpr(file.path(ex, "chambered_covr"), layout = "chambered",
                                 key = file.path(ex, "keys", "keyfile3_CovR.xlsx")))
  expect_equal(ncol(x$layers$raw), 126)
  expect_false(anyNA(x$samples$group))
  x <- suppressMessages(normalize(correct_low(x), "quantile"))
  h <- suppressMessages(detect.hits(x, controls = "HC", group_by = "cohort", fold_threshold = 5, diff_threshold = 2000))
  expect_true(any(grepl("SARS-CoV-2", h$analyte[1:5])))
  q <- suppressMessages(quant.hits(x, controls = "HC", group_by = "cohort"))
  expect_gt(nrow(q), 0)
})

test_that("Luminex example imports and bridge-normalizes", {
  f <- file.path(ex, "luminex", "Luminex25_wide_norm.xlsx")
  skip_if(!nzchar(ex) || !file.exists(f))
  lx <- suppressMessages(read_luminex(f))
  expect_equal(dim(lx), c(343, 6449))
  lx <- suppressMessages(normalize(lx, "bridge", batch = c("assay", "quadrant")))
  # the example is already bridge-normalized, so factors are close to 1
  expect_equal(median(qc(lx)$normalization$factor), 1, tolerance = 0.01)
  expect_true(all(abs(qc(lx)$normalization$factor - 1) < 0.1))
  h <- suppressMessages(detect.hits(lx, controls = "BD", examine = "APS1", fold_threshold = 5, diff_threshold = 500))
  expect_true(any(grepl("IFN", h$analyte[1:5])))
})
