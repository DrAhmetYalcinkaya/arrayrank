test_that("analytes-as-rows with a group row (old layout) is read", {
  df <- data.frame(Protein = c("Group", "A", "B"), S1 = c("C", "1", "2"), S2 = c("P", "3", "4"))
  expect_message(as_arrayset(df), "first row")
  x <- suppressMessages(as_arrayset(df))
  expect_equal(dim(x), c(2, 2))
  expect_equal(x$samples$group, c("C", "P"))
  expect_equal(unname(x$layers$raw["B", "S2"]), 4)
})

test_that("samples-as-rows keeps numeric metadata out of the analytes", {
  tidy <- data.frame(Sample = paste0("S", 1:4), Group = c("C", "C", "P", "P"),
                     Age = c(30, 40, 50, 60), IL6 = c(1, 2, 30, 4), TNF = c(5, 6, 7, 80))
  x <- as_arrayset(tidy, meta_cols = "Age")
  expect_equal(x$analytes$analyte_id, c("IL6", "TNF"))
  expect_equal(x$samples$Age, c(30, 40, 50, 60))
  expect_equal(x$samples$group, c("C", "C", "P", "P"))
})

test_that("long data is read and round-trips through get_data", {
  long <- data.frame(sample_id = rep(c("S1", "S2"), each = 2), group = rep(c("C", "P"), each = 2),
                     analyte = rep(c("A", "B"), 2), value = 1:4)
  x <- as_arrayset(long)
  back <- get_data(x, format = "long")
  expect_equal(back$value, 1:4)
  expect_equal(back$group, long$group)
  w <- get_data(x)
  expect_equal(names(w), c("analyte", "S1", "S2"))
  ws <- get_data(x, samples_as_rows = TRUE)
  expect_equal(ws$A, c(1, 3))
  expect_error(as_arrayset(rbind(long, long[1, ])), "duplicated")
})

test_that("get_data returns the last layer and errors on missing ones", {
  x <- as_arrayset(data.frame(analyte = "A", S1 = -5, S2 = 50), groups = c("a", "b"))
  expect_equal(get_data(x)$S1, -5)
  x <- suppressMessages(correct_low(x))
  expect_true(get_data(x)$S1 < 10)
  expect_error(get_data(x, "normalized"), "not in this arrayset")
  both <- get_data(x, c("raw", "corrected"))
  expect_named(both, c("raw", "corrected"))
})

test_that("subsetting keeps layers and metadata aligned", {
  m <- matrix(1:12, 3, dimnames = list(c("A", "B", "C"), paste0("S", 1:4)))
  x <- suppressMessages(correct_low(as_arrayset(m, groups = c("a", "a", "b", "b"))))
  y <- x[c("A", "C"), c(TRUE, FALSE, TRUE, FALSE)]
  expect_equal(dim(y), c(2, 2))
  expect_equal(colnames(y$layers$corrected), c("S1", "S3"))
  expect_equal(y$samples$sample_id, c("S1", "S3"))
})

test_that("export_xlsx writes one sheet per layer plus metadata", {
  m <- matrix(c(1, 2, 3, 4), 2, dimnames = list(c("A", "B"), c("S1", "S2")))
  x <- suppressMessages(correct_low(as_arrayset(m, groups = c("a", "b"))))
  f <- tempfile(fileext = ".xlsx")
  suppressMessages(export_xlsx(x, f))
  expect_equal(readxl::excel_sheets(f), c("Raw", "Corrected", "Samples", "Analytes"))
  raw <- readxl::read_xlsx(f, "Raw")
  expect_equal(raw$S2, c(3, 4))
  suppressMessages(export_xlsx(x, f, meta_rows = TRUE))
  top <- readxl::read_xlsx(f, "Raw")
  expect_equal(top$analyte[1], "group")
})
