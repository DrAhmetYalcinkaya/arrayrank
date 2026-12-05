# Synthetic GenePix files with the same structure as real HuProt and
# chambered slides (no real data is shipped with the package).

gpr_header <- function(n_extra_imagefile_lines = 1) {
  c('ATF\t1.0', '30\t56',
    '"Type=GenePix Results 3"',
    '"GalFile=C:\\test.gal"',
    paste0('"ImageFiles=C:\\a.tif 2', strrep("\nC:\\b.tif 3", n_extra_imagefile_lines), '"'),
    '"Creator=GenePix Pro 7.3.1.0"')
}

gpr_cols <- c("Block", "Column", "Row", "Name", "ID", "X", "Y", "Dia.",
              "F635 Median", "F635 Mean", "B635", "B635 Median", "F635 % Sat.",
              "F532 Median", "F532 Mean", "B532 Median", "Flags")

write_gpr <- function(path, spots) {
  d <- data.frame(Block = spots$Block, Column = spots$Column, Row = spots$Row,
                  Name = spots$Name, ID = spots$ID, X = 0, Y = 0, Dia. = 100,
                  fmed = spots$fg, fmean = spots$fg, b = spots$bg, bmed = spots$bg,
                  sat = spots$sat %||% 0, gmed = 10, gmean = 10, gbmed = 5,
                  Flags = spots$flags %||% 0)
  names(d) <- gpr_cols
  hdr <- paste(paste0('"', gpr_cols, '"'), collapse = "\t")
  body <- apply(d, 1, function(r) {
    r <- trimws(r)
    r[4:5] <- paste0('"', r[4:5], '"')
    paste(r, collapse = "\t")
  })
  writeLines(c(gpr_header(), hdr, body), path)
  invisible(path)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# HuProt-like slide: clones in duplicate pairs, two clones sharing a name,
# Buffer/ND blanks and anti-human IgG references.
huprot_spots <- function(scale = 1, bump = NULL) {
  clones <- data.frame(Name = c("RAB8A", "NAGK", "NAGK", "ERBB3", "TP53", "IFNA2"),
                       clone = c("JHU00260", "JHU00055", "JHU09999", "JHU00028", "JHU00100", "JHU00200"),
                       base = c(100, 200, 300, 400, 500, 50))
  rows <- list()
  r <- 0
  for (i in seq_len(nrow(clones))) {
    for (rep in 1:2) {
      r <- r + 1
      val <- clones$base[i] * scale
      if (!is.null(bump) && clones$Name[i] %in% names(bump)) val <- bump[[clones$Name[i]]]
      rows[[length(rows) + 1]] <- data.frame(Block = 1, Column = i, Row = rep, Name = clones$Name[i],
                                             ID = sprintf("%s.B1C%dR%d", clones$clone[i], i, rep),
                                             fg = val + 20 + rep, bg = 20)
    }
  }
  ctrl <- data.frame(Block = 2, Column = 1:8, Row = 1,
                     Name = c(rep("Anti-human IgG 100ng/ul", 2), rep("Anti-human IgG 25ng/ul", 2),
                              rep("Buffer", 2), "BSA", "BSA"),
                     ID = "Control", fg = c(5000, 5100, 1500, 1400, 15, 25, 300, 310) * scale + 20, bg = 20)
  nd <- data.frame(Block = 2, Column = 9:10, Row = 1, Name = "ND", ID = "ND", fg = c(30, 50), bg = 20)
  do.call(rbind, c(rows, list(ctrl, nd)))
}

# Chambered-like slide: 21 blocks, each with every ID twice, EMPTY spots,
# goat anti-human IgG and IgM.
chambered_spots <- function(block_scale = rep(1, 21), hit = NULL) {
  ids <- data.frame(Name = c("IL6", "TNF", "IFNA2", "goatanti-HuIgG", "goatanti-HuIgM", "EMPTY", "EMPTY", "EMPTY",
                             "EMPTY", "EMPTY", "EMPTY", "CXCL8", "CXCL8"),
                    ID = c("1A1", "1A2", "1A3", "2G3", "2G4", "E1", "E2", "E3", "E4", "E5", "E6", "1D18", "1L10"),
                    base = c(100, 200, 50, 8000, 6000, 5, 6, 7, 8, 9, 10, 300, 320))
  out <- list()
  for (b in 1:21) {
    for (rep in 1:2) {
      v <- ids$base * block_scale[b]
      if (!is.null(hit) && b %in% hit$blocks) v[ids$Name == hit$name] <- hit$value
      out[[length(out) + 1]] <- data.frame(Block = b, Column = seq_len(nrow(ids)), Row = rep,
                                           Name = ids$Name, ID = ids$ID, fg = v + 40, bg = 40)
    }
  }
  do.call(rbind, out)
}

fixture_dir <- function() {
  d <- file.path(tempdir(), "arrayrank_fixtures")
  if (dir.exists(d)) return(d)
  dir.create(file.path(d, "huprot"), recursive = TRUE)
  dir.create(file.path(d, "chambered"), recursive = TRUE)
  write_gpr(file.path(d, "huprot", "9000001.gpr"), huprot_spots(1))
  write_gpr(file.path(d, "huprot", "CDI9000002.gpr"), huprot_spots(2, bump = list(IFNA2 = 20000)))
  write_gpr(file.path(d, "huprot", "9000003.gpr"), huprot_spots(1.5))
  write_gpr(file.path(d, "chambered", "GBL9100001.gpr"),
            chambered_spots(hit = list(name = "IFNA2", value = 30000, blocks = c(3, 6))))
  write_gpr(file.path(d, "chambered", "GBL9100002.gpr"), chambered_spots(block_scale = seq(0.5, 1.5, length.out = 21)))
  d
}

chambered_key <- function() {
  ids <- c(sprintf("Arr9100001Block%02d", 1:21), sprintf("Arr9100002Block%02d", 1:21))
  data.frame(Formatted_ID = ids, Sample = paste0("S", seq_along(ids)),
             Group = rep(c("HC", "HC", "APS1"), 14), stringsAsFactors = FALSE)
}

# Small long Luminex export: 2 assays x 2 quadrants, bridge and blank wells.
luminex_long <- function() {
  set.seed(3)
  wells <- expand.grid(assay = c("Assay 1", "Assay 2"), quadrant = 1:2, w = 1:6, stringsAsFactors = FALSE)
  rep_n <- (wells$quadrant - 1) * 2 + wells$w
  wells$sample_id <- ifelse(wells$w <= 2, ifelse(rep_n == 1, "replicate", paste0("replicate_", rep_n)),
                            ifelse(wells$w == 3, ifelse(wells$quadrant == 1, "blank", "blank_2"),
                                   paste0("P", wells$quadrant, wells$w)))
  wells$cohort <- ifelse(wells$w >= 4, ifelse(wells$w == 6, "APS1", "HC"), NA)
  beads <- c("IL6", "IFNW1", "Empty", "anti-human IgG")
  batch_f <- c("Assay 1" = 1, "Assay 2" = 2)
  out <- do.call(rbind, lapply(seq_along(beads), function(k) {
    v <- c(100, 80, 20, 1000)[k] * batch_f[wells$assay] * ifelse(grepl("^blank", wells$sample_id), 0.1, 1)
    v[beads[k] == "IFNW1" & wells$cohort %in% "APS1"] <- 30000
    data.frame(wells[, c("assay", "sample_id", "quadrant", "cohort")], bead_id = k, antigen_name = beads[k],
               mfi = unname(v), qc_flag = NA_character_, stringsAsFactors = FALSE)
  }))
  out$qc_flag[out$antigen_name == "IL6" & out$sample_id == "P14" & out$assay == "Assay 1" & out$quadrant == 1] <- "low_bead_count"
  out$qc_flag[out$antigen_name == "IL6" & out$sample_id == "P15" & out$assay == "Assay 1" & out$quadrant == 1] <- "low_higg"
  out
}
