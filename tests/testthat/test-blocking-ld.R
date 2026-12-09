# Tests: LD blocking, C++ against R --------------------------------------------------
#
# make_blocks_c() runs the C++ blocking. make_blocks() is the R implementation it was ported
# from, kept for clarity and testing. Running both over the same chromosomes, with every
# combination of settings, checks that the port does what the R says, for both extension
# methods. Small worked examples then check the R itself.

# A chromosome of n markers with block structure: markers fall in runs of 1-7 that share high
# LD, with low LD between runs. Pairs more than window markers apart are left out, as an LD
# window leaves them out. nan_rate of the non-adjacent pairs, and adjacent_nan_rate of the
# adjacent ones, are NaN, as an LD table built outside HapSelect may hold.
random_chromosome <- function(seed, n = 30, window = 8, nan_rate = 0, adjacent_nan_rate = 0) {
  set.seed(seed)
  sizes <- integer()
  while (sum(sizes) < n) sizes <- c(sizes, sample(1:7, 1))
  group <- rep(seq_along(sizes), sizes)[seq_len(n)]

  pairs <- which(upper.tri(diag(n)), arr.ind = TRUE)
  pairs <- pairs[pairs[, 2] - pairs[, 1] <= window, , drop = FALSE]
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  same <- group[pairs[, 1]] == group[pairs[, 2]]
  ld <- ifelse(same, stats::runif(nrow(pairs), 0.5, 1), stats::runif(nrow(pairs), 0, 0.5))

  non_adjacent <- which(pairs[, 2] - pairs[, 1] > 1)
  ld[non_adjacent[stats::runif(length(non_adjacent)) < nan_rate]] <- NaN
  adjacent <- which(pairs[, 2] - pairs[, 1] == 1)
  ld[adjacent[stats::runif(length(adjacent)) < adjacent_nan_rate]] <- NaN

  names <- sprintf("m%02d", seq_len(n))
  list(
    ld = data.frame(Chrom = 1L, Locus1 = pairs[, 1], Locus2 = pairs[, 2],
                    Name1 = names[pairs[, 1]], Name2 = names[pairs[, 2]], LD = ld,
                    stringsAsFactors = FALSE),
    map = data.frame(SNP = names, Chromosome = 1L, Position = seq_len(n) * 1000,
                     stringsAsFactors = FALSE)
  )
}

block_settings <- function() {
  expand.grid(method = c("flanking", "average"), start = c("LD", "beginning"),
              tolerance = 0:3, tol_reset = c(TRUE, FALSE), threshold = c(0.3, 0.5, 0.8),
              stringsAsFactors = FALSE)
}

# Block one chromosome with the given settings, by the C++ or by the R implementation
block_with <- function(chromosome, settings, implementation = c("cpp", "r")) {
  implementation <- match.arg(implementation)
  run <- function() {
    chromo_blocking(chr = 1L, ld = chromosome$ld, map = chromosome$map,
                    method = settings$method, tolerance = settings$tolerance,
                    tol_reset = settings$tol_reset, threshold = settings$threshold,
                    start = settings$start)
  }
  if (implementation == "cpp") return(run())

  local_mocked_bindings(make_blocks_c = make_blocks)
  run()
}

describe_settings <- function(settings) {
  paste(names(settings), unlist(settings), sep = " = ", collapse = ", ")
}


# C++ against R ---------------------------------------------------------------------

test_that("the C++ and R blocking agree on every setting, across random chromosomes", {
  settings <- block_settings()

  for (seed in 1:6) {
    chromosome <- random_chromosome(seed)
    for (i in seq_len(nrow(settings))) {
      s <- settings[i, ]
      expect_identical(block_with(chromosome, s, "cpp"), block_with(chromosome, s, "r"),
                       info = paste0("seed ", seed, ": ", describe_settings(s)))
    }
  }
})

test_that("the C++ and R blocking agree when some LD values are NaN", {
  settings <- block_settings()

  for (seed in 11:13) {
    chromosome <- random_chromosome(seed, nan_rate = 0.2)
    for (i in seq_len(nrow(settings))) {
      s <- settings[i, ]
      expect_identical(block_with(chromosome, s, "cpp"), block_with(chromosome, s, "r"),
                       info = paste0("seed ", seed, ": ", describe_settings(s)))
    }
  }
})

test_that("every marker on the chromosome lands in exactly one block, whatever the settings", {
  settings <- block_settings()
  chromosome <- random_chromosome(21, n = 40)

  for (i in seq_len(nrow(settings))) {
    s <- settings[i, ]
    blocks <- block_with(chromosome, s, "cpp")
    expect_setequal(unlist(blocks), chromosome$map$SNP)
    expect_equal(length(unlist(blocks)), nrow(chromosome$map), info = describe_settings(s))
  }
})

test_that("blocks never interleave: each covers a run of neighbouring markers", {
  settings <- block_settings()
  chromosome <- random_chromosome(22, n = 40)
  position <- setNames(seq_len(nrow(chromosome$map)), chromosome$map$SNP)

  for (i in seq_len(nrow(settings))) {
    s <- settings[i, ]
    for (block in block_with(chromosome, s, "cpp")) {
      at <- sort(position[block])
      expect_equal(unname(diff(at)), rep(1L, length(at) - 1), info = describe_settings(s))
    }
  }
})


# The average method, worked by hand --------------------------------------------------
#
# m2-m3 is the strongest adjacent pair, so it seeds the first block with start = "LD".
# m4 is in high LD with m3, the edge it would join, but low LD with m2:
#   flanking compares m4 with m3 alone:      0.9                -> joins at threshold 0.6
#   average compares m4 with m2 and m3:      (0.2 + 0.9) / 2 = 0.55 -> stays out at 0.6
# m1 sits to the left the same way: 0.9 with m2, the edge, and 0.1 with m3.

average_fixture <- function() {
  ld <- data.frame(
    Chrom = 1L,
    Locus1 = c(1, 1, 1, 2, 2, 3),
    Locus2 = c(2, 3, 4, 3, 4, 4),
    Name1 = c("m1", "m1", "m1", "m2", "m2", "m3"),
    Name2 = c("m2", "m3", "m4", "m3", "m4", "m4"),
    LD = c(0.9, 0.1, 0.1, 0.95, 0.2, 0.9),
    stringsAsFactors = FALSE
  )
  map <- data.frame(SNP = paste0("m", 1:4), Chromosome = 1L, Position = 1:4 * 100)
  list(ld = ld, map = map)
}

block_average_fixture <- function(method, threshold) {
  f <- average_fixture()
  chromo_blocking(chr = 1L, ld = f$ld, map = f$map, method = method, tolerance = 0,
                  tol_reset = TRUE, threshold = threshold, start = "LD")
}

test_that("flanking compares a candidate with the block's edge marker only", {
  expect_equal(block_average_fixture("flanking", 0.6), list(c("m1", "m2", "m3", "m4")))
})

test_that("average compares a candidate with every marker already in the block", {
  # m1 averages (0.9 + 0.1) / 2 = 0.5 with m2 and m3; m4 averages 0.55
  expect_equal(block_average_fixture("average", 0.6), list(c("m2", "m3"), "m1", "m4"))

  # At 0.52 m4's average clears the bar and m1's does not. m4 joins first, as the block grows
  # left and then right, so m1 is compared with m2 and m3 only
  expect_equal(block_average_fixture("average", 0.52), list(c("m2", "m3", "m4"), "m1"))

  # At 0.45 both clear it. m1 joins on the left first, so m4 is then compared with m1 too:
  # (0.1 + 0.2 + 0.9) / 3 = 0.4, which no longer clears it
  expect_equal(block_average_fixture("average", 0.45), list(c("m1", "m2", "m3"), "m4"))
})

test_that("both implementations give the worked average blocks", {
  f <- average_fixture()
  for (threshold in c(0.6, 0.52, 0.45)) {
    s <- list(method = "average", start = "LD", tolerance = 0, tol_reset = TRUE, threshold = threshold)
    expect_identical(block_with(f, s, "cpp"), block_with(f, s, "r"), info = paste("threshold", threshold))
  }
})


# Guards ---------------------------------------------------------------------------------

test_that("a seed pair holding a marker already in a block is passed over", {
  # make_blocks drops every pair touching a block once the block is made, so a seed can only
  # hold an assigned marker if it was assigned before blocking began
  f <- average_fixture()
  names <- f$map$SNP
  adjacent <- f$ld[f$ld$Locus2 == f$ld$Locus1 + 1, ]
  lookup <- setNames(f$ld$LD, paste(f$ld$Name1, f$ld$Name2, sep = ","))
  assigned <- setNames(c(FALSE, TRUE, FALSE, FALSE), names)

  for (fn in list(make_blocks_c, make_blocks)) {
    result <- fn(ld_lookup = lookup, ld_adj = adjacent, marker_names = names,
                 marker_idx = setNames(seq_along(names), names), marker_positions = f$map$Position,
                 first_marker = names[1], last_marker = names[4], assigned = assigned,
                 method = "flanking", threshold = 0.6, tolerance = 0, tol_reset = TRUE, start = "LD")
    # m2-m3 and m1-m2 hold the assigned m2, so m3-m4 seeds the only block
    expect_equal(result[[1]], list(c("m3", "m4")))
    expect_equal(unname(result[[2]]), c(FALSE, TRUE, TRUE, TRUE))
  }
})

test_that("perform_ld_blocking rejects an LD table it cannot use", {
  f <- average_fixture()

  expect_error(perform_ld_blocking("not a table", f$map), "ld must be a data frame")
  expect_error(perform_ld_blocking(f$ld[, -6], f$map), "ld must be a data frame")

  bad <- f$ld
  bad$LD[1] <- 1.5
  expect_error(perform_ld_blocking(bad, f$map), "between 0 and 1")
  bad$LD <- as.character(f$ld$LD)
  expect_error(perform_ld_blocking(bad, f$map), "between 0 and 1")
})

test_that("a chromosome the map has no markers for is reported, not blocked empty", {
  f <- average_fixture()
  f$map$Chromosome <- 2L

  expect_error(chromo_blocking(chr = 1L, ld = f$ld, map = f$map, method = "flanking", tolerance = 0,
                               tol_reset = TRUE, threshold = 0.6, start = "LD"),
               "The map has no markers on chromosome 1")
})

test_that("blocking chromosomes in parallel gives the same blocks as in turn", {
  skip_on_cran()
  local_quiet_progress()
  one <- random_chromosome(31)
  two <- random_chromosome(32)
  two$ld$Chrom <- 2L
  two$map$Chromosome <- 2L
  two$map$SNP <- sub("^m", "c", two$map$SNP)
  two$ld$Name1 <- sub("^m", "c", two$ld$Name1)
  two$ld$Name2 <- sub("^m", "c", two$ld$Name2)
  ld <- rbind(one$ld, two$ld)
  map <- rbind(one$map, two$map)
  withr::local_options(HapSelect.cpu_cores = 2)

  serial <- perform_ld_blocking(ld, map, threshold = 0.5, parallel = FALSE)
  parallel <- perform_ld_blocking(ld, map, threshold = 0.5, parallel = TRUE)

  expect_identical(parallel, serial)
  expect_named(serial, c("1", "2"))
})


# Fixed bugs -------------------------------------------------------------------------------

# Chromosome of n markers whose LD table holds only the pairs given, as name pairs with values
ld_from_pairs <- function(n, pairs, chrom = 1L, prefix = "m") {
  names <- paste0(prefix, seq_len(n))
  ld <- data.frame(Chrom = chrom, Locus1 = pairs$i, Locus2 = pairs$j,
                   Name1 = names[pairs$i], Name2 = names[pairs$j], LD = pairs$ld,
                   stringsAsFactors = FALSE)
  list(ld = ld, map = data.frame(SNP = names, Chromosome = chrom, Position = seq_len(n) * 100,
                                 stringsAsFactors = FALSE))
}

test_that("a chromosome with no adjacent pairs gives a block per marker, by either implementation", {
  # As left by an r-squared floor that every adjacent pair fell below
  f <- ld_from_pairs(4, data.frame(i = c(1, 2), j = c(3, 4), ld = c(0.8, 0.9)))

  for (start in c("LD", "beginning")) {
    s <- list(method = "flanking", start = start, tolerance = 0, tol_reset = TRUE, threshold = 0.5)
    expected <- as.list(paste0("m", 1:4))
    expect_equal(block_with(f, s, "cpp"), expected, info = start)
    expect_equal(block_with(f, s, "r"), expected, info = start)
  }
})

test_that("a NaN adjacent pair cannot seed a block", {
  # m1-m2 holds no LD value; m3-m4 is the only pair that can seed
  f <- ld_from_pairs(4, data.frame(i = c(1, 1, 2, 2, 3, 1), j = c(2, 3, 3, 4, 4, 4),
                                   ld = c(NaN, 0.1, 0.2, 0.1, 0.9, 0.1)))
  s <- list(method = "flanking", start = "LD", tolerance = 0, tol_reset = TRUE, threshold = 0.5)

  expect_equal(block_with(f, s, "cpp"), list(c("m3", "m4"), "m1", "m2"))
  expect_equal(block_with(f, s, "r"), list(c("m3", "m4"), "m1", "m2"))

  # Every adjacent pair NaN leaves nothing to seed from
  f$ld$LD[f$ld$Locus2 == f$ld$Locus1 + 1] <- NaN
  expect_equal(block_with(f, s, "cpp"), as.list(paste0("m", 1:4)))
  expect_equal(block_with(f, s, "r"), as.list(paste0("m", 1:4)))
})

test_that("the C++ and R blocking agree when adjacent LD values are NaN", {
  settings <- block_settings()

  for (seed in 41:43) {
    chromosome <- random_chromosome(seed, nan_rate = 0.2, adjacent_nan_rate = 0.2)
    for (i in seq_len(nrow(settings))) {
      s <- settings[i, ]
      expect_identical(block_with(chromosome, s, "cpp"), block_with(chromosome, s, "r"),
                       info = paste0("seed ", seed, ": ", describe_settings(s)))
    }
  }
})

test_that("markers absorbed past a gap keep their place in the block", {
  # m1-m2 seeds. Extending right, m3 and m4 fall below the threshold against m2, and m5 clears
  # it, so with tolerance 2 all three join, in position order
  r2 <- function(i, j) if (i == 1 && j == 2) 0.95 else if (j == 5) 0.9 else 0.1
  pairs <- t(utils::combn(5, 2))
  f <- ld_from_pairs(5, data.frame(i = pairs[, 1], j = pairs[, 2], ld = mapply(r2, pairs[, 1], pairs[, 2])))
  s <- list(method = "flanking", start = "LD", tolerance = 2, tol_reset = TRUE, threshold = 0.5)

  expect_equal(block_with(f, s, "cpp"), list(paste0("m", 1:5)))
  expect_equal(block_with(f, s, "r"), list(paste0("m", 1:5)))
})

test_that("every block lists its markers in position order, whatever the settings", {
  settings <- block_settings()
  chromosome <- random_chromosome(23, n = 40)
  position <- setNames(seq_len(nrow(chromosome$map)), chromosome$map$SNP)

  for (i in seq_len(nrow(settings))) {
    s <- settings[i, ]
    for (block in block_with(chromosome, s, "cpp")) {
      expect_false(is.unsorted(position[block]), info = describe_settings(s))
    }
  }
})

test_that("a chromosome with no LD pairs gives a block per marker, with a warning", {
  local_quiet_progress()
  one <- ld_from_pairs(3, data.frame(i = c(1, 1, 2), j = c(2, 3, 3), ld = 0.9))
  map <- rbind(one$map,
               data.frame(SNP = c("c1", "c2"), Chromosome = 2L, Position = c(100, 200)),
               data.frame(SNP = "u1", Chromosome = 3L, Position = 100))

  expect_warning(blocks <- perform_ld_blocking(one$ld, map, threshold = 0.5),
                 "no LD pairs on chromosomes 2, 3")

  expect_named(blocks, c("1", "2", "3"))
  expect_equal(blocks[["1"]], list(c("m1", "m2", "m3")))
  expect_equal(blocks[["2"]], list("c1", "c2"))
  expect_equal(blocks[["3"]], list("u1"))
})

test_that("an LD table covering every chromosome blocks without a warning", {
  local_quiet_progress()
  one <- ld_from_pairs(3, data.frame(i = c(1, 1, 2), j = c(2, 3, 3), ld = 0.9))

  expect_no_warning(perform_ld_blocking(one$ld, one$map, threshold = 0.5))
})
