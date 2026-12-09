# Fixtures --------------------------------------------------------------------
#
# Three-marker, four-individual, two-block dataset designed so expected
# haplotype effects can be worked out by hand (center = TRUE):
#
#   Genotypes (rows = markers, cols = individuals):
#         ind1  ind2  ind3  ind4
#     m1:   0     2     1     1      mean = 1.0
#     m2:   1     0     2     1      mean = 1.0
#     m3:   2     1     0     2      mean = 1.25
#
#   Marker effects: m1 = 0.5, m2 = -0.3, m3 = 0.8
#
#   Block B1 (m1, m2) — four distinct haplotypes:
#     ind1 "01":  (-1)*0.5 + ( 0)*(-0.3) = -0.5
#     ind2 "20":  ( 1)*0.5 + (-1)*(-0.3) =  0.8
#     ind3 "12":  ( 0)*0.5 + ( 1)*(-0.3) = -0.3
#     ind4 "11":  ( 0)*0.5 + ( 0)*(-0.3) =  0.0
#     Block_Var = mean(0.25, 0.64, 0.09, 0.00) = 0.245
#
#   Block B2 (m3) — three distinct haplotypes:
#     ind1 "2":  ( 0.75)*0.8 =  0.6
#     ind2 "1":  (-0.25)*0.8 = -0.2
#     ind3 "0":  (-1.25)*0.8 = -1.0
#     ind4 "2":  ( 0.75)*0.8 =  0.6
#     Block_Var = mean(0.36, 0.04, 1.00, 0.36) = 0.44

make_gebv_geno <- function() {
  data.frame(
    marker = c("m1", "m2", "m3"),
    chrom  = 1L,
    pos    = c(100L, 200L, 300L),
    ind1   = c(0L, 1L, 2L),
    ind2   = c(2L, 0L, 1L),
    ind3   = c(1L, 2L, 0L),
    ind4   = c(1L, 1L, 2L),
    stringsAsFactors = FALSE
  )
}

make_gebv_marker_effects <- function() {
  data.frame(
    SNP    = c("m1", "m2", "m3"),
    Effect = c(0.5, -0.3, 0.8),
    stringsAsFactors = FALSE
  )
}

make_gebv_haploblocks <- function() {
  data.frame(
    Block_ID = c("B1", "B2"),
    Block    = c("m1;m2", "m3"),
    Chrom    = 1L,
    stringsAsFactors = FALSE
  )
}


# Tests: output structure -----------------------------------------------------

test_that("local GEBV computation returns a named list with correct structure", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  expect_type(result, "list")
  expect_named(result, c("Haploblocks", "Haplotype_ID_Matrix", "Haplotype_Effect_Matrix", "Haplotypes"))

  # Haploblocks data frame
  expect_named(result$Haploblocks, c("Block_ID", "Block", "Chrom", "Num_Uniq_Hap", "Block_Var", "Unique_Haplo_Block_Var"))
  expect_equal(nrow(result$Haploblocks), 2L)
  expect_equal(result$Haploblocks$Num_Uniq_Hap[result$Haploblocks$Block_ID == "B1"], 4L)
  expect_equal(result$Haploblocks$Num_Uniq_Hap[result$Haploblocks$Block_ID == "B2"], 3L)

  # Haplotype_Effect_Matrix: rows = blocks, cols = individuals
  eff <- result$Haplotype_Effect_Matrix
  expect_equal(nrow(eff), 2L)
  expect_equal(ncol(eff), 4L)
  expect_equal(row.names(eff), c("B1", "B2"))
  expect_equal(colnames(eff),  c("ind1", "ind2", "ind3", "ind4"))

  # Haplotype_ID_Matrix: same shape, values are haplotype ID strings
  ids <- result$Haplotype_ID_Matrix
  expect_equal(nrow(ids), 2L)
  expect_equal(ncol(ids), 4L)
  expect_true(all(grepl("^B[12]:\\d+$", unlist(ids))))

  # Haplotypes lookup table
  expect_named(result$Haplotypes, c("Block_ID", "Haplo_ID", "Haplotype", "Haplotype_Effect"))
  expect_equal(nrow(result$Haplotypes), 7L)  # 4 unique in B1 + 3 unique in B2
})


# Tests: haplotype effect values ----------------------------------------------

test_that("local GEBV computation computes correct haplotype effects with center = TRUE", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  eff <- result$Haplotype_Effect_Matrix

  expect_equal(eff["B1", "ind1"], -0.5, tolerance = 1e-10)
  expect_equal(eff["B1", "ind2"],  0.8, tolerance = 1e-10)
  expect_equal(eff["B1", "ind3"], -0.3, tolerance = 1e-10)
  expect_equal(eff["B1", "ind4"],  0.0, tolerance = 1e-10)

  expect_equal(eff["B2", "ind1"],  0.6, tolerance = 1e-10)
  expect_equal(eff["B2", "ind2"], -0.2, tolerance = 1e-10)
  expect_equal(eff["B2", "ind3"], -1.0, tolerance = 1e-10)
  expect_equal(eff["B2", "ind4"],  0.6, tolerance = 1e-10)
})


# Tests: block variance -------------------------------------------------------

test_that("local GEBV computation computes correct block variance", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  blocks <- result$Haploblocks
  expect_equal(blocks$Block_Var[blocks$Block_ID == "B1"], 0.245, tolerance = 1e-10)
  expect_equal(blocks$Block_Var[blocks$Block_ID == "B2"], 0.44,  tolerance = 1e-10)
})


# Tests: missing genotypes ----------------------------------------------------

test_that("set_missing_NA = TRUE produces NA effect for any individual with a missing genotype in the block", {
  local_quiet_progress()
  geno           <- make_gebv_geno()
  geno$ind1[geno$marker == "m2"] <- NA_integer_

  result <- .compute_local_block_effects(
    geno           = geno,
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  eff <- result$Haplotype_Effect_Matrix

  # ind1 has a missing genotype in B1, so its effect there must be NA
  expect_true(is.na(eff["B1", "ind1"]))

  # ind1 has no missing genotype in B2, so its effect there must not be NA
  expect_false(is.na(eff["B2", "ind1"]))

  # Other individuals at B1 are unaffected
  expect_false(is.na(eff["B1", "ind2"]))
  expect_false(is.na(eff["B1", "ind3"]))
  expect_false(is.na(eff["B1", "ind4"]))
})


# Tests: marker_pecov (haplo_test) -------------------------------------------

make_gebv_pecov <- function() {
  m <- diag(c(0.1, 0.2, 0.3))
  rownames(m) <- colnames(m) <- c("m1", "m2", "m3")
  m
}

test_that("local GEBV computation adds PEV and p-value columns when marker_pecov is supplied", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    marker_pecov   = make_gebv_pecov(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  expect_true("Haplotype_PEV"     %in% names(result$Haplotypes))
  expect_true("Haplotype_P_Value" %in% names(result$Haplotypes))

  # PEV is a quadratic form — always >= 0
  expect_true(all(result$Haplotypes$Haplotype_PEV >= 0, na.rm = TRUE))

  # p-values in [0, 1] where defined
  pvals <- result$Haplotypes$Haplotype_P_Value
  expect_true(all(pvals[!is.nan(pvals)] >= 0 & pvals[!is.nan(pvals)] <= 1))
})


test_that("local GEBV computation computes correct PEV values with diagonal marker_pecov", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    marker_pecov   = make_gebv_pecov(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  hap <- result$Haplotypes

  # B1 (m1, m2), means = (1.0, 1.0), pecov = diag(0.1, 0.2)
  #   PEV = sum(h_centered_i^2 * C_ii)
  #   "0,1" → centered (-1,  0) → 1*0.1 + 0*0.2 = 0.1
  #   "2,0" → centered ( 1, -1) → 1*0.1 + 1*0.2 = 0.3
  #   "1,2" → centered ( 0,  1) → 0*0.1 + 1*0.2 = 0.2
  #   "1,1" → centered ( 0,  0) → 0
  b1 <- hap[hap$Block_ID == "B1", ]
  expect_equal(b1$Haplotype_PEV[b1$Haplotype == "0,1"], 0.1, tolerance = 1e-10)
  expect_equal(b1$Haplotype_PEV[b1$Haplotype == "2,0"], 0.3, tolerance = 1e-10)
  expect_equal(b1$Haplotype_PEV[b1$Haplotype == "1,2"], 0.2, tolerance = 1e-10)
  expect_equal(b1$Haplotype_PEV[b1$Haplotype == "1,1"], 0.0, tolerance = 1e-10)

  # B2 (m3), mean = 1.25, pecov = diag(0.3)
  #   "2" → centered ( 0.75) → 0.5625 * 0.3 = 0.16875
  #   "1" → centered (-0.25) → 0.0625 * 0.3 = 0.01875
  #   "0" → centered (-1.25) → 1.5625 * 0.3 = 0.46875
  b2 <- hap[hap$Block_ID == "B2", ]
  expect_equal(b2$Haplotype_PEV[b2$Haplotype == "2"], 0.16875, tolerance = 1e-10)
  expect_equal(b2$Haplotype_PEV[b2$Haplotype == "1"], 0.01875, tolerance = 1e-10)
  expect_equal(b2$Haplotype_PEV[b2$Haplotype == "0"], 0.46875, tolerance = 1e-10)
})


test_that("local GEBV computation p-values satisfy 2*(1 - pnorm(|effect/sqrt(PEV)|))", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    marker_pecov   = make_gebv_pecov(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  hap   <- result$Haplotypes
  valid <- hap[!is.na(hap$Haplotype_PEV) & hap$Haplotype_PEV > 0, ]
  expected_pval <- 2 * (1 - pnorm(abs(valid$Haplotype_Effect / sqrt(valid$Haplotype_PEV))))
  expect_equal(valid$Haplotype_P_Value, expected_pval, tolerance = 1e-10)
})


test_that("local GEBV computation does not add PEV columns when marker_pecov is absent", {
  local_quiet_progress()
  result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  expect_false("Haplotype_PEV"     %in% names(result$Haplotypes))
  expect_false("Haplotype_P_Value" %in% names(result$Haplotypes))
})


test_that("set_missing_NA = FALSE imputes missing genotypes rather than returning NA", {
  local_quiet_progress()
  geno           <- make_gebv_geno()
  geno$ind1[geno$marker == "m2"] <- NA_integer_

  result <- .compute_local_block_effects(
    geno           = geno,
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    set_missing_NA = FALSE,
    mean_adjust    = TRUE
  )

  # Missing genotype is zeroed after centering rather than propagated as NA:
  # ind1 at B1: m1=0 centered→-1, m2=NA→0 after centering+impute
  # effect = (-1)*0.5 + 0*(-0.3) = -0.5
  expect_false(is.na(result$Haplotype_Effect_Matrix["B1", "ind1"]))
  expect_equal(result$Haplotype_Effect_Matrix["B1", "ind1"], -0.5, tolerance = 1e-10)
})


test_that("parallel local GEBV matches serial results, on 2 workers", {
  skip_if(future::availableCores() < 2, "needs 2 cores")
  local_quiet_progress()
  withr::local_options(HapSelect.cpu_cores = 2L)
  # Record that the chunks really go to 2 workers, rather than the single-worker path
  real_future_map <- furrr::future_map
  workers_used <- NULL
  local_mocked_bindings(future_map = function(...) {
    workers_used <<- future::nbrOfWorkers()
    real_future_map(...)
  }, .package = "furrr")

  serial_result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    marker_pecov   = make_gebv_pecov(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE,
    parallel       = FALSE
  )

  parallel_result <- .compute_local_block_effects(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    marker_pecov   = make_gebv_pecov(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE,
    parallel       = TRUE,
    chunk_size     = 1
  )

  expect_equal(parallel_result$Haploblocks, serial_result$Haploblocks, tolerance = 1e-10)
  expect_equal(parallel_result$Haplotype_ID_Matrix, serial_result$Haplotype_ID_Matrix)
  expect_equal(parallel_result$Haplotype_Effect_Matrix, serial_result$Haplotype_Effect_Matrix, tolerance = 1e-10)
  expect_equal(parallel_result$Haplotypes, serial_result$Haplotypes, tolerance = 1e-10)
  expect_equal(workers_used, 2)
})


# Tests: wrapper equivalence --------------------------------------------------

test_that("compute_local_GEBV and compute_haplotype_effects produce identical output", {
  local_quiet_progress()
  args <- list(
    geno           = make_gebv_geno(),
    marker_effects = make_gebv_marker_effects(),
    haploblocks_df = make_gebv_haploblocks(),
    marker_pecov   = make_gebv_pecov(),
    set_missing_NA = TRUE,
    mean_adjust    = TRUE
  )

  result_gebv  <- do.call(compute_local_GEBV,       args)
  result_haplo <- do.call(compute_haplotype_effects, args)

  expect_equal(result_gebv, result_haplo)
})


# Tests: missing genotypes ----------------------------------------------------------------

test_that("an individual missing every marker in a block gets NA there, either way missing values are handled", {
  local_quiet_progress()
  geno <- make_gebv_geno()
  geno[1:2, "ind2"] <- NA

  for (set_missing_NA in c(TRUE, FALSE)) {
    result <- .compute_local_block_effects(geno, make_gebv_marker_effects(), make_gebv_haploblocks(),
                                           set_missing_NA = set_missing_NA)
    effects <- result$Haplotype_Effect_Matrix

    expect_true(is.na(effects["B1", "ind2"]), info = set_missing_NA)
    # Its other block, and everyone else, are unaffected
    expect_false(anyNA(effects["B2", ]), info = set_missing_NA)
    expect_false(anyNA(effects["B1", c("ind1", "ind3", "ind4")]), info = set_missing_NA)
  }
})


# Tests: input checks ---------------------------------------------------------------------

test_that("check_haploblocks_df needs Block, Block_ID and Chrom, with markers as text split by ';'", {
  blocks <- make_gebv_haploblocks()

  expect_error(check_haploblocks_df(blocks[, c("Block_ID", "Block")]), "'Block', 'Block_ID', and 'Chrom'")
  bad <- blocks
  bad$Block <- factor(bad$Block)
  expect_error(check_haploblocks_df(bad), "not a factor")
  bad <- blocks
  bad$Block[2] <- NA
  expect_error(check_haploblocks_df(bad), "separated by a ';'")
  # A trailing ";" is harmless: strsplit() drops the empty piece after it
  for (empty in c(";m1", "m1;;m2")) {
    bad <- blocks
    bad$Block[1] <- empty
    expect_error(check_haploblocks_df(bad), "empty marker IDs", info = empty)
  }
  expect_warning(check_haploblocks_df(transform(blocks, Block = c("m1", "m3"))), "single marker blocks")
  expect_no_warning(check_haploblocks_df(blocks))
})

test_that("check_effects turns marker names into text and effects into numbers, with a warning", {
  effects <- make_gebv_marker_effects()

  expect_equal(expect_no_warning(check_effects(effects)), effects)

  numeric_names <- data.frame(SNP = 1:3, Effect = effects$Effect)
  expect_warning(checked <- check_effects(numeric_names), "Coerced SNP names to characters")
  expect_equal(checked$SNP, c("1", "2", "3"))

  text_effects <- data.frame(SNP = effects$SNP, Effect = as.character(effects$Effect), stringsAsFactors = FALSE)
  expect_warning(checked <- check_effects(text_effects), "Coercing marker effects for trait Effect to numeric")
  expect_equal(checked$Effect, effects$Effect)
})

test_that("a marker covariance matrix of the wrong size is rejected", {
  local_quiet_progress()

  expect_error(.compute_local_block_effects(make_gebv_geno(), make_gebv_marker_effects(), make_gebv_haploblocks(),
                                            marker_pecov = diag(2)),
               "number of rows and columns equal to the number of markers")
})


# Tests: splitting the work for parallel runs ---------------------------------------------

test_that("chunk counts follow each group's cost, and every group gets at least one", {
  expect_equal(unname(allocate_chunk_counts(c(a = 1, b = 3), c(a = 10L, b = 10L), 6)), c(2, 4))
  # Fewer chunks asked for than there are groups still gives each group one
  expect_equal(unname(allocate_chunk_counts(c(a = 1, b = 3, c = 2), c(a = 5L, b = 5L, c = 5L), 2)), c(1, 1, 1))
  # Groups that cost nothing share the chunks evenly
  expect_equal(unname(allocate_chunk_counts(c(a = 0, b = 0), c(a = 10L, b = 10L), 6)), c(3, 3))
})

test_that("chunks a group cannot use, having too few blocks, go to the groups that can", {
  # b's cost earns it 5 chunks but it has only 2 blocks; the 3 left over go to a
  counts <- allocate_chunk_counts(c(a = 1, b = 9), c(a = 5L, b = 2L), 6)

  expect_equal(unname(counts), c(4, 2))
  expect_equal(sum(counts), 6)
  # When every group is full, the spare chunks are dropped
  expect_equal(unname(allocate_chunk_counts(c(a = 1, b = 1), c(a = 1L, b = 1L), 5)), c(1, 1))
})

test_that("blocks are packed into chunks of similar cost, each block exactly once", {
  costs <- c(a = 5, b = 4, c = 3, d = 2, e = 1)

  chunks <- make_balanced_chunks(names(costs), costs, 2)

  # Largest first, each into the lighter chunk: a | b, c | a, d | a, d, e
  expect_equal(chunks, list(c("a", "d", "e"), c("b", "c")))
  expect_equal(make_balanced_chunks(names(costs), costs, 10), as.list(names(costs)))
  expect_equal(make_balanced_chunks(names(costs), costs, 0), list(names(costs)[order(-costs)]))
})

test_that("each chunk carries just the markers its blocks need, indexed from the chunk", {
  local_quiet_progress()
  geno <- make_gebv_geno()
  prep <- prepare_local_gebv_inputs(geno, make_gebv_marker_effects(), make_gebv_haploblocks(), make_gebv_pecov())

  payloads <- build_gebv_chunk_payloads(prep, make_gebv_haploblocks(), workers = 1, chunk_size = 1)

  expect_length(payloads, 2)
  blocks <- setNames(strsplit(make_gebv_haploblocks()$Block, ";"), make_gebv_haploblocks()$Block_ID)
  for (payload in payloads) {
    expect_equal(payload$chunk_marker_ids, unlist(blocks[payload$block_ids], use.names = FALSE))
    for (b in payload$block_ids) {
      local <- payload$block_local_idx[[b]]
      expect_equal(payload$chunk_marker_ids[local], blocks[[b]])
      expect_equal(unname(payload$geno_chunk[local, , drop = FALSE]),
                   unname(as.matrix(geno[match(blocks[[b]], geno$marker), 4:7])))
      expect_equal(unname(payload$effect_chunk[local]),
                   make_gebv_marker_effects()$Effect[match(blocks[[b]], make_gebv_marker_effects()$SNP)])
      expect_equal(dim(payload$pecov_chunk), rep(length(payload$chunk_marker_ids), 2))
    }
  }
})

test_that("parallel mode with one core works through the chunks in turn, matching serial", {
  local_quiet_progress()
  withr::local_options(HapSelect.cpu_cores = 1L)
  local_mocked_bindings(future_map = function(...) stop("should not start workers"), .package = "furrr")
  args <- list(make_gebv_geno(), make_gebv_marker_effects(), make_gebv_haploblocks(), make_gebv_pecov())

  serial <- do.call(.compute_local_block_effects, c(args, parallel = FALSE))
  chunked <- do.call(.compute_local_block_effects, c(args, parallel = TRUE, chunk_size = 1))

  expect_equal(chunked, serial)
})

test_that("without mean adjustment, a missing genotype is filled with its marker's mean", {
  local_quiet_progress()
  geno <- make_gebv_geno()
  geno[1, "ind2"] <- NA

  result <- .compute_local_block_effects(geno, make_gebv_marker_effects(), make_gebv_haploblocks(),
                                         set_missing_NA = FALSE, mean_adjust = FALSE)

  # ind2 at B1: m1 missing, filled with mean(0, 1, 1) = 2/3; m2 = 0. Effects 0.5 and -0.3
  expect_equal(result$Haplotype_Effect_Matrix["B1", "ind2"], 2/3 * 0.5 + 0 * -0.3)
  # ind1 at B1, uncentred: 0 * 0.5 + 1 * -0.3
  expect_equal(result$Haplotype_Effect_Matrix["B1", "ind1"], -0.3)
})


# Tests: missing markers ------------------------------------------------------------------

test_that("a block marker missing from geno or the effects is named, with the table missing it", {
  local_quiet_progress()
  run <- function(geno = make_gebv_geno(), effects = make_gebv_marker_effects(), blocks = make_gebv_haploblocks()) {
    .compute_local_block_effects(geno, effects, blocks)
  }

  expect_error(run(geno = make_gebv_geno()[1:2, ]), "1 block marker\\(s\\) missing from geno: m3")
  expect_error(run(effects = make_gebv_marker_effects()[1:2, ]), "1 block marker\\(s\\) missing from marker_effects: m3")
  many <- transform(make_gebv_haploblocks(), Block = c("m1;m2", paste0("x", 1:7, collapse = ";")))
  expect_error(run(blocks = many), "7 block marker\\(s\\) missing from geno: x1, x2, x3, x4, x5, \\.\\.\\.")
})

test_that("markers in no block need neither a genotype nor an effect", {
  local_quiet_progress()
  expected <- .compute_local_block_effects(make_gebv_geno(), make_gebv_marker_effects(), make_gebv_haploblocks())
  extra_effect <- rbind(make_gebv_marker_effects(), data.frame(SNP = "m9", Effect = 1))
  extra_geno <- rbind(make_gebv_geno(), data.frame(marker = "m9", chrom = 1L, pos = 900L,
                                                   ind1 = 1L, ind2 = 1L, ind3 = 1L, ind4 = 1L))

  expect_equal(.compute_local_block_effects(make_gebv_geno(), extra_effect, make_gebv_haploblocks()), expected)
  expect_equal(.compute_local_block_effects(extra_geno, make_gebv_marker_effects(), make_gebv_haploblocks()), expected)
})

test_that("parallel chunks keep each chromosome's blocks together", {
  local_quiet_progress()
  blocks <- data.frame(Block_ID = paste0("B", 1:4), Block = c("m1", "m2", "m3", "m1;m2"),
                       Chrom = c(1L, 2L, 1L, 2L), stringsAsFactors = FALSE)
  prep <- suppressWarnings(prepare_local_gebv_inputs(make_gebv_geno(), make_gebv_marker_effects(), blocks))

  payloads <- build_gebv_chunk_payloads(prep, blocks, workers = 1, chunk_size = 100)

  chrom <- setNames(blocks$Chrom, blocks$Block_ID)
  for (payload in payloads) expect_length(unique(chrom[payload$block_ids]), 1)
  expect_setequal(unlist(lapply(payloads, `[[`, "block_ids")), blocks$Block_ID)
})
