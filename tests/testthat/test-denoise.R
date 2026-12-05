grp <- function() {
  m <- rbind(A = c(10, 12, 14, 100, 200), B = c(5, 5, 5, 5, 50))
  colnames(m) <- paste0("S", 1:5)
  as_arrayset(m, groups = c("C", "C", "C", "P", "P"))
}

test_that("control methods subtract per-analyte noise and floor at zero", {
  x <- suppressMessages(denoise(grp(), "control_mean_sd", k = 2, controls = "C"))
  n <- qc(x)$denoise$noise
  expect_equal(n[1], 12 + 2 * 2)
  expect_equal(n[2], 5)
  expect_equal(unname(x$layers$denoised["A", ]), c(0, 0, 0, 84, 184))
  q <- suppressMessages(denoise(grp(), "control_quantile", q = 0.5, controls = "C"))
  expect_equal(qc(q)$denoise$noise[1], 12)
  expect_error(denoise(grp(), "control_mean_sd"), "needs controls")
})

test_that("robust noise needs no controls", {
  x <- suppressMessages(denoise(grp(), "robust", k = 0))
  expect_equal(qc(x)$denoise$noise[1], 14)
})

test_that("blank spots carry into normalized scale", {
  d <- fixture_dir()
  x <- suppressMessages(read_gpr(file.path(d, "chambered"), layout = "chambered", key = chambered_key()))
  r <- suppressMessages(denoise(x, "blank", layer = "raw"))
  expect_equal(qc(r)$denoise$noise, x$samples$blank_level)
  n <- suppressMessages(normalize(x, "median"))
  dn <- suppressMessages(denoise(n, "blank"))
  f <- qc(n)$normalization$factor
  expect_equal(qc(dn)$denoise$noise, x$samples$blank_level * f, tolerance = 1e-6)
})

test_that("blank wells and blank analytes work for Luminex", {
  lx <- suppressMessages(read_luminex(luminex_long()))
  a <- suppressMessages(denoise(lx, "blank"))
  expect_match(a$log[[length(a$log)]]$params$method, "analytes")
  w <- suppressMessages(denoise(lx, "blank", blank_source = "wells", batch = "assay", k = 0))
  expect_equal(names(qc(w)$denoise), c("analyte_id", "Assay 1", "Assay 2"))
  expect_equal(qc(w)$denoise[qc(w)$denoise$analyte_id == "IL6", "Assay 1"], 10)
})
