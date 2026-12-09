# Tests: block selection, and whether parent selection finds the best parents --------------
#
# The parent selection problems here are small enough to score every possible set of parents,
# so the genetic algorithm's answer can be checked against the true best. Sets are scored by a
# scorer written here from the definitions, rather than by the package's fitness functions:
#
#   localGEBV: for each block, the best (or, when minimising, the lowest) midparent value
#              (a + b) / 2 over every pair of chosen parents, selfs included for "selfing";
#              summed over blocks
#   haplotype: the same over pairs of the chosen parents' haplotypes, summed rather than
#              averaged, with the pairs each strategy allows

# select_top_blocks ------------------------------------------------------------------------

# Four blocks over five individuals, in the layout compute_local_GEBV() returns: effects with
# a row per block, and blocks listed out of variance order
top_blocks_fixture <- function() {
  effects <- matrix(1:20, nrow = 4, dimnames = list(paste0("b", 1:4), paste0("ind", 1:5)))
  list(Haploblocks = data.frame(Block_ID = paste0("b", 1:4), Block_Var = c(0.1, 0.4, 0.3, 0.2),
                                stringsAsFactors = FALSE),
       Haplotype_Effect_Matrix = effects)
}

test_that("select_top_blocks keeps the n blocks with the most variance, in that order", {
  selected <- select_top_blocks(top_blocks_fixture(), n = 2)

  expect_equal(selected$Haploblocks_GA$Block_ID, c("b2", "b3"))
  # The GA reads individuals as rows and blocks as columns
  expect_equal(dimnames(selected$Haplotype_Effect_Matrix_GA), list(paste0("ind", 1:5), c("b2", "b3")))
  expect_equal(selected$Haplotype_Effect_Matrix_GA$b2, unname(top_blocks_fixture()$Haplotype_Effect_Matrix["b2", ]))
})

test_that("select_top_blocks keeps a share of the blocks, rounding up", {
  expect_equal(select_top_blocks(top_blocks_fixture(), perc_total = 0.5)$Haploblocks_GA$Block_ID, c("b2", "b3"))
  expect_equal(select_top_blocks(top_blocks_fixture(), perc_total = 0.6)$Haploblocks_GA$Block_ID, c("b2", "b3", "b4"))
  expect_equal(select_top_blocks(top_blocks_fixture(), perc_total = 1)$Haploblocks_GA$Block_ID, c("b2", "b3", "b4", "b1"))
})

test_that("select_top_blocks keeps the fewest blocks holding a share of the variance", {
  # Shares in order: b2 0.4, then 0.7, 0.9, 1.0
  expect_equal(select_top_blocks(top_blocks_fixture(), perc_of_total_var = 0.65)$Haploblocks_GA$Block_ID,
               c("b2", "b3"))
  expect_equal(select_top_blocks(top_blocks_fixture(), perc_of_total_var = 0.7)$Haploblocks_GA$Block_ID,
               c("b2", "b3"))
  expect_equal(select_top_blocks(top_blocks_fixture(), perc_of_total_var = 1)$Haploblocks_GA$Block_ID,
               c("b2", "b3", "b4", "b1"))
})

test_that("select_top_blocks keeps everything else in the object", {
  selected <- select_top_blocks(top_blocks_fixture(), n = 2)

  expect_equal(selected[c("Haploblocks", "Haplotype_Effect_Matrix")],
               top_blocks_fixture()[c("Haploblocks", "Haplotype_Effect_Matrix")])
})

test_that("select_top_blocks takes exactly one way of choosing, as a number", {
  obj <- top_blocks_fixture()
  msg <- "only one of the following is non-null and numerical"

  expect_error(select_top_blocks(obj), msg)
  expect_error(select_top_blocks(obj, n = 2, perc_total = 0.5), msg)
  expect_error(select_top_blocks(obj, n = "2"), msg)
  expect_error(select_top_blocks(obj, perc_total = "0.5"), msg)
})

test_that("select_top_blocks rejects shares outside 0 to 1, and more blocks than there are", {
  obj <- top_blocks_fixture()

  expect_error(select_top_blocks(obj, perc_total = 0), "between 0 and 1")
  expect_error(select_top_blocks(obj, perc_total = 1.5), "between 0 and 1")
  expect_error(select_top_blocks(obj, perc_of_total_var = -0.1), "between 0 and 1")
  expect_error(select_top_blocks(obj, perc_of_total_var = 1.5), "between 0 and 1")
  expect_error(select_top_blocks(obj, n = 5), "n exceeds the number of available blocks")
})

test_that("parent selection asks for select_top_blocks() when it has not been run", {
  obj <- top_blocks_fixture()

  expect_error(get_effect_matrix(obj), "select_top_blocks")
  expect_error(get_block_matrix(obj), "select_top_blocks")
  expect_error(local_gebv_parent_selection(obj, monitor = FALSE), "select_top_blocks")
})


# Scoring parent sets, from the definitions ---------------------------------------------------

score_local_gebv <- function(effects, chosen, selfing, maximize) {
  pairs <- t(utils::combn(chosen, 2))
  if (selfing) pairs <- rbind(pairs, cbind(chosen, chosen))
  pick <- if (maximize) max else min
  sum(vapply(seq_len(ncol(effects)), function(b) {
    pick((effects[pairs[, 1], b] + effects[pairs[, 2], b]) / 2)
  }, numeric(1)))
}

score_haplotype <- function(effects, chosen_individuals, strategy, maximize) {
  rows <- which(sub("_[^_]+$", "", rownames(effects)) %in% chosen_individuals)
  pairs <- t(utils::combn(rows, 2))
  if (strategy == "OPV") pairs <- rbind(pairs, cbind(rows, rows))
  if (strategy == "OHS") {
    owner <- sub("_[^_]+$", "", rownames(effects))
    pairs <- pairs[owner[pairs[, 1]] != owner[pairs[, 2]], , drop = FALSE]
  }
  pick <- if (maximize) max else min
  sum(vapply(seq_len(ncol(effects)), function(b) {
    pick(effects[pairs[, 1], b] + effects[pairs[, 2], b])
  }, numeric(1)))
}

# The best score over every set of n_founders of the individuals
best_possible <- function(individuals, n_founders, score, maximize) {
  sets <- utils::combn(individuals, n_founders, simplify = FALSE)
  scores <- vapply(sets, score, numeric(1))
  if (maximize) max(scores) else min(scores)
}

# 8 individuals and 4 blocks: 56 possible sets of 3 parents
local_gebv_search_obj <- function() {
  set.seed(101)
  m <- matrix(round(stats::rnorm(8 * 4), 2), nrow = 8,
              dimnames = list(paste0("ind", 1:8), paste0("B", 1:4)))
  list(Haplotype_Effect_Matrix_GA = as.data.frame(m))
}

# 7 individuals with 2 haplotypes each, and 3 blocks: 35 possible sets of 3 parents. The
# individuals are named so that alphabetical order differs from the order they are listed in.
haplotype_search_obj <- function() {
  set.seed(202)
  individuals <- c("ind9", "ind10", "ind2", "ind11", "ind1", "ind3", "ind20")
  rows <- paste0(rep(individuals, each = 2), "_", rep(1:2, length(individuals)))
  m <- matrix(round(stats::rnorm(length(rows) * 3), 2), nrow = length(rows),
              dimnames = list(rows, paste0("B", 1:3)))
  list(Haplotype_Effect_Matrix_GA = as.data.frame(m))
}

run_search <- function(select, obj, strategy, maximize) {
  set.seed(7)
  select(haploblock_obj = obj, strategy = strategy, n_founders = 3, popSize = 40, maxiter = 80,
         run = 80, maximize = maximize, monitor = FALSE)
}


# Parent selection finds the best parents -------------------------------------------------------

test_that("localGEBV parent selection finds the best parents, maximising or minimising", {
  local_quiet_progress()
  obj <- local_gebv_search_obj()
  effects <- as.matrix(obj$Haplotype_Effect_Matrix_GA)

  for (strategy in c("selfing", "no_selfing")) {
    for (maximize in c(TRUE, FALSE)) {
      label <- paste(strategy, if (maximize) "maximising" else "minimising")
      score <- function(chosen) score_local_gebv(effects, chosen, strategy == "selfing", maximize)

      result <- run_search(local_gebv_parent_selection, obj, strategy, maximize)
      chosen <- result$selected_founders$indices

      expect_equal(score(chosen), best_possible(seq_len(8), 3, score, maximize), info = label)
      # The fitness reported is on the user's scale, the score of the parents chosen
      expect_equal(result$GA@fitnessValue, score(chosen), info = label)
      expect_equal(result$selected_founders$individuals, rownames(effects)[chosen], info = label)
    }
  }
})

test_that("haplotype parent selection finds the best parents, maximising or minimising", {
  local_quiet_progress()
  obj <- haplotype_search_obj()
  effects <- as.matrix(obj$Haplotype_Effect_Matrix_GA)
  individuals <- unique(sub("_[^_]+$", "", rownames(effects)))

  for (strategy in c("OPV", "Haploid_OHS", "OHS")) {
    for (maximize in c(TRUE, FALSE)) {
      label <- paste(strategy, if (maximize) "maximising" else "minimising")
      score <- function(chosen) score_haplotype(effects, chosen, strategy, maximize)

      result <- run_search(haplotype_parent_selection, obj, strategy, maximize)
      chosen <- result$selected_founders$individuals

      expect_equal(score(chosen), best_possible(individuals, 3, score, maximize), info = label)
      expect_equal(result$GA@fitnessValue, score(chosen), info = label)
      expect_length(unique(chosen), 3)
    }
  }
})

test_that("minimising reports every generation's fitness on the user's scale", {
  local_quiet_progress()
  obj <- local_gebv_search_obj()

  result <- run_search(local_gebv_parent_selection, obj, "no_selfing", maximize = FALSE)

  # When minimising, a generation's best is its lowest fitness
  expect_equal(unname(result$GA@summary[, "max"]) <= unname(result$GA@summary[, "mean"]),
               rep(TRUE, nrow(result$GA@summary)))
  expect_equal(result$GA@fitnessValue, min(result$GA@summary[, "max"]))
})


# Fixed bugs -------------------------------------------------------------------------------

test_that("select_top_blocks keeps individuals as rows when one block is kept", {
  obj <- top_blocks_fixture()

  for (selected in list(select_top_blocks(obj, n = 1), select_top_blocks(obj, perc_total = 0.25),
                        select_top_blocks(obj, perc_of_total_var = 0.4))) {
    expect_equal(dimnames(selected$Haplotype_Effect_Matrix_GA), list(paste0("ind", 1:5), "b2"))
    expect_equal(selected$Haplotype_Effect_Matrix_GA$b2, unname(obj$Haplotype_Effect_Matrix["b2", ]))
  }
})

test_that("parent selection runs on a single selected block", {
  local_quiet_progress()
  selected <- select_top_blocks(top_blocks_fixture(), n = 1)

  set.seed(1)
  result <- local_gebv_parent_selection(selected, "no_selfing", n_founders = 2, popSize = 10,
                                        maxiter = 5, monitor = FALSE)

  expect_equal(nrow(result$selected_founders), 2)
})

test_that("select_top_blocks takes n as a whole number of at least 1", {
  obj <- top_blocks_fixture()

  for (bad in list(0, -1, 2.5, NA_real_, c(1, 2))) {
    expect_error(select_top_blocks(obj, n = bad), "n must be a whole number of at least 1")
  }
  expect_equal(select_top_blocks(obj, n = 2L)$Haploblocks_GA$Block_ID, c("b2", "b3"))
})

test_that("parent selection asks for 2 to as many founders as there are individuals", {
  local_quiet_progress()
  lgebv <- select_top_blocks(top_blocks_fixture(), n = 4)
  haplotype <- haplotype_search_obj()

  for (bad in list(0, 1, 2.5, NA_real_, c(2, 3))) {
    expect_error(local_gebv_parent_selection(lgebv, n_founders = bad, monitor = FALSE),
                 "n_founders must be a whole number from 2 to 5", info = format(bad))
    expect_error(haplotype_parent_selection(haplotype, n_founders = bad, monitor = FALSE),
                 "n_founders must be a whole number from 2 to 7", info = format(bad))
  }
  expect_error(local_gebv_parent_selection(lgebv, n_founders = 6, monitor = FALSE),
               "n_founders must be a whole number from 2 to 5.*6 were asked for, from 5 individuals")
  expect_error(haplotype_parent_selection(haplotype, n_founders = 8, monitor = FALSE),
               "n_founders must be a whole number from 2 to 7")
})

test_that("every individual can be chosen as a founder", {
  local_quiet_progress()
  set.seed(1)
  result <- local_gebv_parent_selection(select_top_blocks(top_blocks_fixture(), n = 4), "no_selfing",
                                        n_founders = 5, popSize = 10, maxiter = 3, monitor = FALSE)

  expect_equal(result$selected_founders$indices, 1:5)
})
