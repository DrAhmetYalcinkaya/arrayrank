test_that("long Luminex export becomes an arrayset with unique IDs and types", {
  lx <- suppressMessages(read_luminex(luminex_long()))
  expect_equal(nrow(lx$analytes), 4)
  expect_true("Assay 1:replicate" %in% lx$samples$sample_id)
  expect_equal(sum(lx$samples$type == "bridge"), 8)
  expect_equal(sum(lx$samples$type == "blank"), 4)
  expect_equal(lx$analytes$type, c("analyte", "analyte", "blank", "reference"))
  expect_equal(lx$samples$group[lx$samples$type == "blank"][1], "blank")
})

test_that("flag actions", {
  long <- luminex_long()
  med <- median(long$mfi[long$antigen_name == "IL6" & is.na(long$qc_flag)])
  lm <- suppressMessages(read_luminex(long))
  expect_equal(unname(lm$layers$raw["IL6", "Assay 1:P14"]), med / 5)
  # low_higg is kept as a value
  expect_equal(unname(lm$layers$raw["IL6", "Assay 1:P15"]), 100)
  expect_true(is.na(suppressMessages(read_luminex(long, flag_action = "na"))$layers$raw["IL6", "Assay 1:P14"]))
  expect_equal(unname(suppressMessages(read_luminex(long, flag_action = "median"))$layers$raw["IL6", "Assay 1:P14"]), med)
  expect_equal(unname(suppressMessages(read_luminex(long, flag_action = "keep"))$layers$raw["IL6", "Assay 1:P14"]), 100)
  expect_equal(nrow(qc(lm)$flags), 1)
})

test_that("wide Luminex tables are read, with quadrant as metadata", {
  long <- luminex_long()
  long$qc_flag <- NULL
  wide <- unique(long[, c("assay", "sample_id", "quadrant", "cohort")])
  for (b in unique(long$antigen_name)) {
    lb <- long[long$antigen_name == b, ]
    wide[[b]] <- lb$mfi[match(paste(wide$assay, wide$sample_id), paste(lb$assay, lb$sample_id))]
  }
  w <- suppressMessages(read_luminex(wide))
  expect_equal(sort(w$analytes$analyte_id), sort(unique(long$antigen_name)))
  expect_true("quadrant" %in% names(w$samples))
  expect_equal(nrow(w$samples), 24)
})
