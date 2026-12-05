test_that("GPR tables are found after multi-line headers", {
  d <- fixture_dir()
  t <- read_gpr_table(file.path(d, "huprot", "9000001.gpr"))
  expect_true(all(c("Block", "Name", "ID", "F635 Mean", "B635 Median") %in% names(t)))
  expect_equal(nrow(t), nrow(huprot_spots()))
})

test_that("HuProt import averages by clone and keeps shared names apart", {
  d <- fixture_dir()
  x <- suppressMessages(read_gpr(file.path(d, "huprot"), layout = "huprot"))
  expect_equal(x$samples$sample_id, c("Arr9000001", "Arr9000003", "Arr9000002"))
  ids <- x$analytes$analyte_id
  expect_true(all(c("NAGK (JHU00055)", "NAGK (JHU09999)", "RAB8A", "ND", "Buffer", "BSA") %in% ids))
  # duplicates (fg 121/122, bg 20) are averaged: 101.5
  expect_equal(unname(x$layers$raw["RAB8A", "Arr9000001"]), 101.5)
  expect_equal(x$analytes$type[ids == "Anti-human IgG 100ng/ul"], "reference")
  expect_equal(x$analytes$type[ids == "Buffer"], "blank")
  expect_equal(x$analytes$type[ids == "BSA"], "control")
  expect_false(anyNA(x$samples$blank_level))
})

test_that("chambered import gives one sample per block in key order", {
  d <- fixture_dir()
  x <- suppressMessages(read_gpr(file.path(d, "chambered"), layout = "chambered", key = chambered_key()))
  expect_equal(ncol(x$layers$raw), 42)
  expect_equal(x$samples$sample_id[1:3], c("Arr9100001Block01", "Arr9100001Block02", "Arr9100001Block03"))
  expect_equal(x$samples$Sample[1:3], c("S1", "S2", "S3"))
  expect_equal(x$samples$group[3], "APS1")
  # EMPTY spread over 6 IDs is averaged into one blank analyte
  expect_true("EMPTY" %in% x$analytes$analyte_id)
  expect_equal(x$analytes$type[x$analytes$analyte_id == "EMPTY"], "blank")
  # a name under 2 IDs stays as two analytes
  expect_true(all(c("CXCL8 (1D18)", "CXCL8 (1L10)") %in% x$analytes$analyte_id))
  # default IgG reference does not catch IgM
  expect_equal(x$analytes$analyte_id[x$analytes$type == "reference"], "goatanti-HuIgG")
  expect_equal(unname(x$layers$raw["IFNA2", "Arr9100001Block03"]), 30000)
})

test_that("flags = 'na' drops flagged spots before averaging", {
  d <- file.path(tempdir(), "flagtest")
  dir.create(d, showWarnings = FALSE)
  s <- huprot_spots()
  s$flags <- 0
  s$flags[s$ID == "JHU00260.B1C1R1"] <- -50
  write_gpr(file.path(d, "9000009.gpr"), s)
  keep <- suppressMessages(read_gpr(d, layout = "huprot"))
  drop <- suppressMessages(read_gpr(d, layout = "huprot", flags = "na"))
  expect_equal(unname(keep$layers$raw["RAB8A", 1]), 101.5)
  expect_equal(unname(drop$layers$raw["RAB8A", 1]), 102)
  expect_equal(qc(keep)$flagged_spots$n_flagged, 1)
})

test_that("discordant duplicates are reported in qc", {
  d <- file.path(tempdir(), "disctest")
  dir.create(d, showWarnings = FALSE)
  s <- huprot_spots()
  s$fg[s$ID == "JHU00100.B1C5R1"] <- 9000
  write_gpr(file.path(d, "9000010.gpr"), s)
  x <- suppressMessages(read_gpr(d, layout = "huprot"))
  expect_equal(qc(x)$discordant$analyte_id, "TP53")
})

test_that("check_key cleans duplicates, pads blocks and stops on conflicts", {
  k <- chambered_key()
  k <- rbind(k, k[1:3, ])
  k$...5 <- NA
  k$Formatted_ID[10] <- "Arr9100001Block1"   # unpadded; becomes a conflicting duplicate of Block01
  ids <- sprintf("Arr9100001Block%02d", 1:21)
  expect_error(suppressWarnings(suppressMessages(check_key(k, ids))), "twice with different values")
  k2 <- rbind(chambered_key(), chambered_key()[1:3, ])
  expect_message(check_key(k2, ids), "exact duplicate")
  out <- suppressMessages(check_key(k2, ids))
  expect_equal(nrow(out), 42)
  expect_equal(names(out)[1], "sample_id")
  k3 <- chambered_key()[-5, ]
  expect_warning(expect_warning(check_key(k3, ids), "not in the key"), "misses blocks")
})

test_that("non-interactive read_gpr without a path errors clearly", {
  skip_if(interactive())
  expect_error(read_gpr(layout = "huprot"), "path is required")
})
