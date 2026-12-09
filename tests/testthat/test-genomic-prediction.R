# Tests: genomic prediction ------------------------------------------------------------------
#
# Marker effects are estimated by ridge regression (rrBLUP) on phenotypes simulated from known
# effects, so the estimates can be checked against the truth, and the variance components and
# accuracies HapSelect reports against values worked out from their definitions.

# n individuals and m markers, with phenotypes from known marker effects plus noise. The
# genetic signal is strong, so ridge regression recovers the effects closely.
prediction_fixture <- function(n = 300, m = 80, seed = 1) {
  set.seed(seed)
  X <- matrix(sample(0:2, n * m, replace = TRUE), nrow = m,
              dimnames = list(NULL, paste0("ind", seq_len(n))))
  geno <- data.frame(SNP = paste0("s", seq_len(m)), Chromosome = 1L, Position = seq_len(m),
                     X, stringsAsFactors = FALSE, check.names = FALSE)
  effects <- stats::rnorm(m, 0, 0.3)
  genetic <- drop(t(X) %*% effects)
  noise_sd <- sqrt(stats::var(genetic) * 0.3 / 0.7)
  BLUE <- data.frame(ID = paste0("ind", seq_len(n)), y = genetic + stats::rnorm(n, 0, noise_sd),
                     stringsAsFactors = FALSE)
  list(geno = geno, BLUE = BLUE, effects = effects, genetic = genetic, true_h2 = 0.7)
}

quietly <- function(expr) {
  utils::capture.output(result <- expr)
  result
}

# Metrics reported while running body, by name
reported_metrics <- function(body) {
  events <- with_machine_logging(function() utils::capture.output(body()))
  metrics <- Filter(function(e) identical(e$event, "metric"), events)
  split(lapply(metrics, function(e) e$values), vapply(metrics, function(e) e$name, character(1)))
}

# GEBVs from mean-centred dosages, by the definition
gebv <- function(geno, effects, ids) {
  X <- t(as.matrix(geno[, ids]))
  drop(sweep(X, 2, colMeans(X)) %*% effects)
}


# Marker effects -----------------------------------------------------------------------------

test_that("create_marker_effects_file recovers known marker effects, in the genotypes' order", {
  local_quiet_progress()
  d <- prediction_fixture()

  for (method in c("VanRaden", "marker_num")) {
    estimated <- quietly(create_marker_effects_file(d$geno, d$BLUE, h2_method = method))

    expect_named(estimated, c("SNP", "Effect"))
    expect_equal(estimated$SNP, d$geno$SNP)
    expect_gt(stats::cor(estimated$Effect, d$effects), 0.85)
  }
})

test_that("the effects do not depend on the order the phenotypes are listed in", {
  local_quiet_progress()
  d <- prediction_fixture()
  shuffled <- d$BLUE[sample(nrow(d$BLUE)), ]

  expect_equal(quietly(create_marker_effects_file(d$geno, shuffled))$Effect,
               quietly(create_marker_effects_file(d$geno, d$BLUE))$Effect, tolerance = 1e-6)
})

test_that("the reported variance components follow from rrBLUP's and each h2 method's scaling", {
  local_quiet_progress()
  d <- prediction_fixture()
  X <- t(as.matrix(d$geno[, d$BLUE$ID]))
  p <- colMeans(X) / 2

  for (method in c("VanRaden", "marker_num")) {
    metrics <- reported_metrics(function() solve_marker_effects(d$geno, d$BLUE, method, 2L, TRUE))
    v <- metrics$variance_components[[1]]

    scale <- if (method == "VanRaden") 2 * sum(p * (1 - p)) else ncol(X)
    expect_equal(v$additive_genetic_variance, v$marker_variance * scale, tolerance = 1e-6, info = method)
    expect_equal(v$h2, v$additive_genetic_variance / (v$additive_genetic_variance + v$residual_variance),
                 tolerance = 1e-6, info = method)
  }

  # VanRaden's scaling estimates the heritability the phenotypes were simulated with
  metrics <- reported_metrics(function() solve_marker_effects(d$geno, d$BLUE, "VanRaden", 2L, TRUE))
  expect_equal(metrics$variance_components[[1]]$h2, d$true_h2, tolerance = 0.15)
})

test_that("missing genotypes are filled with their marker's mean before solving", {
  geno <- data.frame(SNP = c("s1", "s2"), Chromosome = 1, Position = 1:2,
                     a = c(0, 2), b = c(NA, 1), c = c(2, NA))

  imputed <- impute_geno(geno)

  expect_equal(imputed$b, c(1, 1))
  expect_equal(imputed$c, c(2, 1.5))
  expect_equal(imputed[, 1:4], geno[, 1:4])
})

test_that("missing genotypes do not stop the effects being estimated", {
  local_quiet_progress()
  d <- prediction_fixture()
  set.seed(9)
  holes <- cbind(sample(nrow(d$geno), 40, replace = TRUE), sample(4:ncol(d$geno), 40, replace = TRUE))
  for (i in seq_len(nrow(holes))) d$geno[holes[i, 1], holes[i, 2]] <- NA

  estimated <- quietly(create_marker_effects_file(d$geno, d$BLUE))

  expect_false(anyNA(estimated$Effect))
  expect_gt(stats::cor(estimated$Effect, d$effects), 0.8)
})


# Prediction accuracy ------------------------------------------------------------------------

test_that("prediction accuracy is the correlation of GEBVs with the phenotypes", {
  local_quiet_progress()
  d <- prediction_fixture()
  fit <- quietly(solve_marker_effects(d$geno, d$BLUE, "VanRaden", 2L, TRUE))

  accuracy <- compute_prediction_accuracy(d$geno, fit, d$BLUE, TRUE)

  expect_equal(as.numeric(accuracy), stats::cor(gebv(d$geno, fit$u, d$BLUE$ID), d$BLUE$y))
})

test_that("create_marker_effects_file reports the accuracy of its own fit", {
  local_quiet_progress()
  d <- prediction_fixture()
  fit <- quietly(solve_marker_effects(d$geno, d$BLUE, "VanRaden", 2L, TRUE))

  metrics <- reported_metrics(function() create_marker_effects_file(d$geno, d$BLUE))

  expect_equal(metrics$prediction_accuracy[[1]]$accuracy,
               stats::cor(gebv(d$geno, fit$u, d$BLUE$ID), d$BLUE$y), tolerance = 1e-6)
})

test_that("individuals with no phenotype are left out of the fit and the accuracy, not made NA", {
  # Regression test for #70: a missing phenotype made the accuracy NA
  local_quiet_progress()
  d <- prediction_fixture()
  missing <- c(3, 50, 120)
  d$BLUE$y[missing] <- NA

  estimated <- quietly(create_marker_effects_file(d$geno, d$BLUE))
  fit <- quietly(solve_marker_effects(d$geno, d$BLUE, "VanRaden", 2L, TRUE))
  accuracy <- compute_prediction_accuracy(d$geno, fit, d$BLUE, TRUE)

  expect_false(anyNA(estimated$Effect))
  expect_false(is.na(accuracy))
  observed <- !is.na(d$BLUE$y)
  expect_equal(as.numeric(accuracy),
               stats::cor(gebv(d$geno, fit$u, d$BLUE$ID)[observed], d$BLUE$y[observed]))
})


# Cross-validation -----------------------------------------------------------------------------

test_that("n-fold cross-validation validates every individual once, a fold at a time", {
  local_quiet_progress()
  d <- prediction_fixture(n = 210)
  validated <- character()
  trained <- list()
  local_mocked_bindings(
    fit_marker_effects = function(geno, BLUE, ...) {
      trained[[length(trained) + 1]] <<- BLUE[, 1]
      list(u = rep(0.01, nrow(geno)))
    },
    compute_prediction_accuracy = function(geno, marker_effects, BLUE, mean_impute) {
      validated <<- c(validated, BLUE[, 1])
      0.5
    }
  )

  set.seed(4)
  cv <- quietly(n_fold_cross_validation(d$geno, d$BLUE, nfold = 3L))

  expect_equal(cv, rep(0.5, 3))
  expect_setequal(validated, d$BLUE$ID)
  expect_equal(length(validated), nrow(d$BLUE))
  # No fold trains on an individual it validates
  for (i in 1:3) expect_length(intersect(trained[[i]], setdiff(d$BLUE$ID, trained[[i]])), 0)
  expect_equal(sort(lengths(trained)), rep(140, 3))
})

test_that("repeated cross-validation trains on the share asked for, and validates the rest", {
  local_quiet_progress()
  d <- prediction_fixture(n = 210)
  sizes <- list()
  local_mocked_bindings(
    fit_marker_effects = function(geno, BLUE, ...) {
      sizes$train <<- c(sizes$train, nrow(BLUE))
      list(u = rep(0.01, nrow(geno)))
    },
    compute_prediction_accuracy = function(geno, marker_effects, BLUE, mean_impute) {
      sizes$valid <<- c(sizes$valid, nrow(BLUE))
      0.4
    }
  )

  cv <- quietly(cross_validation(d$geno, d$BLUE, train_prop = 0.8, fold = 4L))

  expect_equal(cv, rep(0.4, 4))
  expect_equal(sizes$train, rep(168, 4))
  expect_equal(sizes$valid, rep(42, 4))
})

test_that("cross-validation on real fits gives accuracies near the true one", {
  local_quiet_progress()
  d <- prediction_fixture()
  set.seed(5)

  cv <- quietly(n_fold_cross_validation(d$geno, d$BLUE, nfold = 3L))

  expect_length(cv, 3)
  expect_true(all(cv > 0.5 & cv <= 1))
})

test_that("cross-validation warns on a small population and rejects a bad fold count", {
  local_quiet_progress()
  d <- prediction_fixture(n = 50)

  expect_warning(quietly(n_fold_cross_validation(d$geno, d$BLUE, nfold = 2L)), "small population")
  expect_warning(quietly(cross_validation(d$geno, d$BLUE, fold = 2L)), "small population")

  for (bad in list(5, c(2L, 3L), NA_integer_)) {
    expect_error(suppressWarnings(n_fold_cross_validation(d$geno, d$BLUE, nfold = bad)), "nfold")
    expect_error(suppressWarnings(cross_validation(d$geno, d$BLUE, fold = bad)), "number of folds, fold")
  }
})


# Input checks -------------------------------------------------------------------------------

test_that("the phenotypes must be a data frame of IDs found in geno and numeric values", {
  d <- prediction_fixture(n = 20, m = 10)
  solve <- function(BLUE, ...) fit_marker_effects(d$geno, BLUE, "VanRaden", 2L, TRUE)

  expect_error(solve(d$BLUE$y), "BLUE must be a data frame")
  expect_error(solve(d$BLUE[, 1, drop = FALSE]), "BLUE must be a data frame")
  bad <- d$BLUE
  bad$y <- as.character(bad$y)
  expect_error(solve(bad), "Column 2 of BLUE must be numeric")
  bad <- d$BLUE
  bad$ID[1] <- "nobody"
  expect_error(solve(bad), "exact genotype name")
})

test_that("the ploidy must be a single integer", {
  d <- prediction_fixture(n = 20, m = 10)

  for (bad in list(2, c(2L, 4L), NA_integer_)) {
    expect_error(fit_marker_effects(d$geno, d$BLUE, "VanRaden", bad, TRUE), "integer value for the ploidy")
  }
})

test_that("geno must hold text marker names and dosages from 0 to 20", {
  d <- prediction_fixture(n = 20, m = 10)
  msg <- "columns 1:3 of the genotype file correspond to the map"

  bad <- d$geno
  bad$SNP <- seq_len(nrow(bad))
  expect_error(fit_marker_effects(bad, d$BLUE, "VanRaden", 2L, TRUE), msg)
  bad <- d$geno
  bad[1, 4] <- 25
  expect_error(fit_marker_effects(bad, d$BLUE, "VanRaden", 2L, TRUE), msg)
  bad[1, 4] <- -1
  expect_error(fit_marker_effects(bad, d$BLUE, "VanRaden", 2L, TRUE), msg)
})

test_that("an unknown h2 method is rejected", {
  d <- prediction_fixture(n = 20, m = 10)

  expect_error(fit_marker_effects(d$geno, d$BLUE, "other", 2L, TRUE), "either 'VanRaden' or 'marker_num'")
  expect_error(create_marker_effects_file(d$geno, d$BLUE, h2_method = "other"), "should be one of")
})


# Fixed bugs -------------------------------------------------------------------------------

test_that("phenotype IDs given as a factor are read as names", {
  local_quiet_progress()
  d <- prediction_fixture()
  as_factor <- d$BLUE
  # Levels in a different order to the rows, so the factor's codes are not the column order
  as_factor$ID <- factor(as_factor$ID, levels = rev(as_factor$ID))

  expect_equal(quietly(create_marker_effects_file(d$geno, as_factor))$Effect,
               quietly(create_marker_effects_file(d$geno, d$BLUE))$Effect)
})

test_that("missing genotypes without mean imputation stop with a clear message", {
  d <- prediction_fixture(n = 30, m = 10)
  d$geno[3, "ind10"] <- NA

  expect_error(quietly(create_marker_effects_file(d$geno, d$BLUE, mean_impute = FALSE)),
               "missing genotypes and mean_impute = FALSE")

  # A missing genotype in an individual without a phenotype does not take part in the fit
  d$BLUE <- d$BLUE[d$BLUE$ID != "ind10", ]
  expect_no_error(quietly(create_marker_effects_file(d$geno, d$BLUE, mean_impute = FALSE)))
})

test_that("cross_validation takes a training share strictly between 0 and 1", {
  d <- prediction_fixture(n = 30, m = 10)

  for (bad in list(0, 1, 1.5, -0.2, NA_real_, c(0.5, 0.8), "0.8")) {
    expect_error(suppressWarnings(cross_validation(d$geno, d$BLUE, train_prop = bad, fold = 2L)),
                 "train_prop must be a number between 0 and 1", info = format(bad))
  }
})
