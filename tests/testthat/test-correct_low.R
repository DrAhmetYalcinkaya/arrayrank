mk <- function(v) as_arrayset(data.frame(analyte = paste0("A", seq_along(v)), S1 = v))

test_that("compress is bounded, order-preserving and tames large negatives", {
  v <- c(-5000, -50, -1, 0, 5, 9.99, 10, 500)
  x <- suppressMessages(correct_low(mk(v), floor = 10))
  out <- x$layers$corrected[, 1]
  expect_true(all(out[v < 10] <= 10 & out[v < 10] >= 5))
  expect_equal(unname(out[v >= 10]), c(10, 500))
  expect_false(is.unsorted(out))
  expect_lt(out[1], 5.01)
  expect_equal(qc(x)$low_corrected$n_replaced, 6)
})

test_that("floor, random and none behave as documented", {
  v <- c(-300, -2, 3, 50)
  expect_equal(unname(suppressMessages(correct_low(mk(v), method = "floor"))$layers$corrected[, 1]), c(10, 10, 10, 50))
  r1 <- suppressMessages(correct_low(mk(v), method = "random", seed = 4))$layers$corrected[, 1]
  r2 <- suppressMessages(correct_low(mk(v), method = "random", seed = 4))$layers$corrected[, 1]
  expect_identical(r1, r2)
  expect_false(is.unsorted(r1))
  expect_true(all(r1[1:3] >= 5 & r1[1:3] <= 10))
  expect_equal(unname(suppressMessages(correct_low(mk(v), method = "none"))$layers$corrected[, 1]), v)
})

test_that("NA stays NA", {
  x <- suppressMessages(correct_low(mk(c(NA, -4, 20))))
  expect_true(is.na(x$layers$corrected[1, 1]))
})

test_that("compress keeps very negative values distinct (no ties for quantile normalization)", {
  v <- c(-90000, -50000, -20000, -5000, -4000, 3, 200)
  out <- suppressMessages(correct_low(mk(v)))$layers$corrected[, 1]
  expect_equal(length(unique(out)), length(v))
  expect_false(is.unsorted(out))
})
