# Tests: haploblock_effects class ----------------------------------------------
#
# compute_local_GEBV() and compute_haplotype_effects() return a haploblock_effects object, with
# a subclass for each kind of result. These tests cover the constructor, the shared input check
# and the print method on small objects built with make_test_haploblock_effects().

# 3 blocks over 2 chromosomes, 4 individuals
make_class_effects <- function() {
  matrix(c(0.1, -0.2, 0.3, 0.0,
           0.5,  0.5, -0.5, 0.2,
           -0.1, 0.4, 0.0, 0.3),
         nrow = 3, byrow = TRUE,
         dimnames = list(c("1:1", "1:2", "2:3"), paste0("ind", 1:4)))
}

make_class_obj <- function(type = "local_gebv", ga = FALSE) {
  effects <- make_class_effects()
  haploblocks <- data.frame(
    Block_ID     = rownames(effects),
    Block        = c("m1;m2", "m3;m4", "m5"),
    Chrom        = c(1L, 1L, 2L),
    Num_Uniq_Hap = c(3L, 2L, 4L),
    Block_Var    = c(0.03, 0.17, 0.04),
    stringsAsFactors = FALSE
  )
  if (type == "haplotype") colnames(effects) <- paste0(rep(c("ind1", "ind2"), each = 2), "_", 1:2)
  make_test_haploblock_effects(effects, type = type, haploblocks = haploblocks, ga = ga)
}


# Tests: constructor ------------------------------------------------------------

test_that("create_haploblock_effects sets the subclass for each type", {
  expect_identical(class(make_class_obj("local_gebv")), c("local_gebv_effects", "haploblock_effects", "list"))
  expect_identical(class(make_class_obj("haplotype")),  c("haplotype_effects",  "haploblock_effects", "list"))
})

test_that("create_haploblock_effects keeps the four parts and their names", {
  obj <- make_class_obj()

  expect_named(obj, c("Haploblocks", "Haplotype_ID_Matrix", "Haplotype_Effect_Matrix", "Haplotypes"))
  expect_equal(obj$Haplotype_Effect_Matrix, make_class_effects())
})

test_that("create_haploblock_effects rejects a missing or unknown type", {
  obj <- make_class_obj()

  expect_error(create_haploblock_effects(obj$Haploblocks, obj$Haplotype_ID_Matrix,
                                      obj$Haplotype_Effect_Matrix, obj$Haplotypes),
               "'type' must be one of")
  expect_error(create_haploblock_effects(obj$Haploblocks, obj$Haplotype_ID_Matrix,
                                      obj$Haplotype_Effect_Matrix, obj$Haplotypes, type = "dosage"),
               "'type' must be one of")
})


# Tests: check_haploblock_effects -----------------------------------------------

test_that("check_haploblock_effects accepts a valid object and returns it invisibly", {
  obj <- make_class_obj()

  expect_invisible(check_haploblock_effects(obj))
  expect_identical(check_haploblock_effects(obj), obj)
})

test_that("check_haploblock_effects rejects a plain list with the same parts", {
  obj <- unclass(make_class_obj())

  expect_error(check_haploblock_effects(obj), "must be the output of compute_local_GEBV\\(\\) or compute_haplotype_effects\\(\\)")
})

test_that("check_haploblock_effects names the argument it was given", {
  my_result <- unclass(make_class_obj())

  expect_error(check_haploblock_effects(my_result), "'my_result'")
  expect_error(check_haploblock_effects(my_result, arg = "haplo_obj"), "'haplo_obj'")
})

test_that("check_haploblock_effects rejects a missing or NULL part, naming it", {
  obj <- make_class_obj()
  obj$Haplotypes <- NULL

  expect_error(check_haploblock_effects(obj), "is missing: Haplotypes")
})

test_that("check_haploblock_effects rejects Haploblocks without Block_ID or Block", {
  obj <- make_class_obj()
  obj$Haploblocks$Block <- NULL

  expect_error(check_haploblock_effects(obj), "Block_ID and Block columns")
})

test_that("check_haploblock_effects rejects matrix rows that do not match Block_ID", {
  obj <- make_class_obj()
  obj$Haplotype_Effect_Matrix <- obj$Haplotype_Effect_Matrix[1:2, ]

  expect_error(check_haploblock_effects(obj), "rows of 'obj\\$Haplotype_Effect_Matrix' must match")

  obj <- make_class_obj()
  rownames(obj$Haplotype_ID_Matrix)[1] <- "9:9"

  expect_error(check_haploblock_effects(obj), "rows of 'obj\\$Haplotype_ID_Matrix' must match")
})

test_that("check_haploblock_effects accepts Haploblocks re-sorted by the user", {
  obj <- make_class_obj()
  obj$Haploblocks <- obj$Haploblocks[order(obj$Haploblocks$Block_Var, decreasing = TRUE), ]

  expect_no_error(check_haploblock_effects(obj))
})

test_that("check_haploblock_effects rejects the wrong kind of result when a type is required", {
  expect_error(check_haploblock_effects(make_class_obj("haplotype"), type = "local_gebv"),
               "must be the output of compute_local_GEBV\\(\\), but it holds haplotype effects")
  expect_error(check_haploblock_effects(make_class_obj("local_gebv"), type = "haplotype"),
               "must be the output of compute_haplotype_effects\\(\\), but it holds local GEBV")
})

test_that("check_haploblock_effects reports missing extra parts and where they come from", {
  obj <- make_class_obj()

  expect_error(
    check_haploblock_effects(obj, needs = c("Haploblocks_GA", "Haplotype_Effect_Matrix_GA"),
                             needs_from = "select_top_blocks()"),
    "is missing: Haploblocks_GA, Haplotype_Effect_Matrix_GA. Run select_top_blocks\\(\\) on it first."
  )
  expect_no_error(
    check_haploblock_effects(make_class_obj(ga = TRUE), needs = c("Haploblocks_GA", "Haplotype_Effect_Matrix_GA"))
  )
})


# Tests: print method -------------------------------------------------------------

test_that("print summarises a local GEBV result", {
  out <- capture.output(print(make_class_obj("local_gebv")))

  expect_equal(out[1], "<haploblock_effects: local GEBV>")
  expect_match(out, "Blocks: +3 across 2 chromosomes", all = FALSE)
  expect_match(out, "Individuals: +4", all = FALSE)
  expect_match(out, "Haplotypes/block: +median 3", all = FALSE)
  expect_match(out, "Variance test: +not run", all = FALSE)
  expect_match(out, "Block selection: +not run", all = FALSE)
  expect_match(out, "Parts: +\\$Haploblocks  \\$Haplotype_ID_Matrix  \\$Haplotype_Effect_Matrix  \\$Haplotypes", all = FALSE)
})

test_that("print labels haplotype results by chromosome copies", {
  out <- capture.output(print(make_class_obj("haplotype")))

  expect_equal(out[1], "<haploblock_effects: haplotype effects>")
  expect_match(out, "Chromosome copies: +4", all = FALSE)
  expect_false(any(grepl("Individuals:", out)))
})

test_that("print reports the variance test and block selection once they have run", {
  obj <- make_class_obj(ga = TRUE)
  obj$Haploblocks_GA <- obj$Haploblocks_GA[1:2, ]
  obj$Haploblocks$P_Value <- c(0.01, 0.2, 0.5)

  out <- capture.output(print(obj))

  expect_match(out, "Variance test: +run$", all = FALSE)
  expect_match(out, "Block selection: +2 blocks selected", all = FALSE)
  expect_match(out, "\\$Haploblocks_GA  \\$Haplotype_Effect_Matrix_GA", all = FALSE)
})

test_that("print uses the singular for one chromosome and one selected block", {
  obj <- make_class_obj(ga = TRUE)
  obj$Haploblocks$Chrom <- 1L
  obj$Haploblocks_GA <- obj$Haploblocks_GA[1, ]

  out <- capture.output(print(obj))

  expect_match(out, "Blocks: +3 across 1 chromosome$", all = FALSE)
  expect_match(out, "Block selection: +1 block selected", all = FALSE)
})

test_that("print returns the object invisibly and does not print the matrices", {
  obj <- make_class_obj()

  out <- capture.output(shown <- withVisible(print(obj)))
  expect_false(shown$visible)
  expect_identical(shown$value, obj)
  expect_false(any(grepl("ind1", out)))
})


# Tests: functions that take the object ------------------------------------------

test_that("parent selection refuses the other kind of result", {
  expect_error(
    local_gebv_parent_selection(make_class_obj("haplotype", ga = TRUE), monitor = FALSE),
    "must be the output of compute_local_GEBV\\(\\), but it holds haplotype effects"
  )
  expect_error(
    haplotype_parent_selection(make_class_obj("local_gebv", ga = TRUE), monitor = FALSE),
    "must be the output of compute_haplotype_effects\\(\\), but it holds local GEBV"
  )
})

test_that("parent selection asks for select_top_blocks() when it has not been run", {
  expect_error(
    local_gebv_parent_selection(make_class_obj("local_gebv"), monitor = FALSE),
    "Run select_top_blocks\\(\\) on it first"
  )
})

test_that("functions that take the object reject a plain list", {
  plain <- unclass(make_class_obj(ga = TRUE))
  geno <- data.frame(SNP = paste0("m", 1:5), Chromosome = 1, Position = 1:5,
                     ind1 = 0, ind2 = 1, ind3 = 2, ind4 = 1)
  expected <- "must be the output of compute_local_GEBV\\(\\) or compute_haplotype_effects\\(\\)"

  expect_error(haploblock_var_test(plain, geno, gen_var = 1), expected)
  expect_error(select_top_blocks(plain, n = 1), expected)
  expect_error(local_gebv_parent_selection(plain, monitor = FALSE), expected)
  expect_error(haplotype_parent_selection(plain, monitor = FALSE), expected)
  expect_error(block_variance_manhattan_plot(plain), expected)
  expect_error(block_var_funnel_plot(plain), expected)
  expect_error(plot_haploblocks_variance(plain), expected)
})
