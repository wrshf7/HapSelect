# Tests: haploblock variance test ----------------------------------------------
#
# haploblock_var_test() compares each block's variance against an equal share of the genetic
# variance, scaled by how many independent markers the block holds.

# Two blocks over four markers, in the layout compute_local_GEBV() returns: the first column
# holds each block's markers, separated by ";"
var_test_fixture <- function() {
  geno <- data.frame(
    SNP = paste0("m", 1:4), Chromosome = 1, Position = 1:4 * 100,
    i1 = c(0, 0, 2, 1), i2 = c(1, 1, 0, 1), i3 = c(2, 2, 1, 0),
    i4 = c(0, 1, 2, 2), i5 = c(2, 1, 0, 0),
    stringsAsFactors = FALSE
  )
  haploblock_obj <- list(Haploblocks = data.frame(
    Markers = c("m1;m2", "m3;m4"), Block_ID = c("b1", "b2"), Block_Var = c(0.4, 0.1),
    stringsAsFactors = FALSE
  ))
  list(geno = geno, haploblock_obj = haploblock_obj)
}

test_that("haploblock_var_test runs with threshold left at its default", {
  f <- var_test_fixture()

  default <- haploblock_var_test(f$haploblock_obj, f$geno, gen_var = 1)
  explicit <- haploblock_var_test(f$haploblock_obj, f$geno, gen_var = 1, threshold = 0.9)

  expect_identical(default, explicit)
  expect_true(all(c("Eff_Markers", "P_Value", "FDR") %in% names(default$Haploblocks)))
})


test_that("haploblock_var_test still rejects an invalid threshold", {
  f <- var_test_fixture()

  for (bad in list(-0.1, 1.5, NA_real_, "0.9", c(0.5, 0.9))) {
    expect_error(haploblock_var_test(f$haploblock_obj, f$geno, gen_var = 1, threshold = bad),
                 "valid threshold")
  }
})


test_that("haploblock_var_test requires the genetic variance", {
  f <- var_test_fixture()

  expect_error(haploblock_var_test(f$haploblock_obj, f$geno), "additive genetic variance")
})


test_that("haploblock_var_test scales each block's variance by its independent markers", {
  # m1 and m2 are identical, so their block holds one independent marker. m3 and m4 are
  # uncorrelated, so theirs holds two. m5 is a block on its own.
  geno <- data.frame(
    SNP = paste0("m", 1:5), Chromosome = 1, Position = 1:5 * 100,
    i1 = c(0, 0, 0, 0, 1), i2 = c(1, 1, 2, 0, 0), i3 = c(2, 2, 0, 2, 2), i4 = c(1, 1, 2, 2, 1),
    stringsAsFactors = FALSE
  )
  haploblock_obj <- list(Haploblocks = data.frame(
    Markers = c("m1;m2", "m3;m4", "m5"), Block_ID = c("b1", "b2", "b3"),
    Block_Var = c(0.5, 2, 4), stringsAsFactors = FALSE
  ))
  local_quiet_progress()

  # The genetic variance split evenly over three blocks is 1 per block
  result <- haploblock_var_test(haploblock_obj, geno, gen_var = 3)$Haploblocks

  expect_equal(result$Eff_Markers, c(1, 2, 1))
  expect_equal(result$Test_Stat, c(0.5 * 1, 2 * 2, 4 * 1))
  p <- stats::pchisq(c(0.5, 4, 4), df = 1, lower.tail = FALSE)
  expect_equal(result$P_Value, p)
  expect_equal(result$Bonferroni_P, pmin(1, 3 * p))
  expect_equal(result$FDR, stats::p.adjust(p, method = "BH"))
})

test_that("a lower threshold counts fewer independent markers", {
  # Two markers correlated at r = 1/3, so the first eigenvalue explains (1 + r) / 2 = 2/3 of
  # the variance: a threshold above that needs both markers, one below it needs only one
  geno <- data.frame(
    SNP = c("m1", "m2"), Chromosome = 1, Position = c(100, 200),
    i1 = c(0, 0), i2 = c(2, 0), i3 = c(0, 2), i4 = c(2, 2), i5 = c(2, 2), i6 = c(0, 0),
    stringsAsFactors = FALSE
  )
  haploblock_obj <- list(Haploblocks = data.frame(Markers = "m1;m2", Block_ID = "b1", Block_Var = 1))
  local_quiet_progress()
  expect_equal(stats::cor(t(geno[, -(1:3)]))[1, 2], 1 / 3)

  above <- haploblock_var_test(haploblock_obj, geno, gen_var = 1, threshold = 0.7)
  below <- haploblock_var_test(haploblock_obj, geno, gen_var = 1, threshold = 0.6)

  expect_equal(above$Haploblocks$Eff_Markers, 2)
  expect_equal(below$Haploblocks$Eff_Markers, 1)
})

test_that("haploblock_var_test rejects a genetic variance that is not one positive number", {
  f <- var_test_fixture()

  for (bad in list(0, -1, NA_real_, "1", c(1, 2))) {
    expect_error(haploblock_var_test(f$haploblock_obj, f$geno, gen_var = bad), "additive genetic variance")
  }
})
