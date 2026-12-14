# Fixtures --------------------------------------------------------------------

# 3-individual, 2-block matrix for localGEBV fitness unit tests.
#
# Values are chosen so scores can be worked out by hand:
#
#          B1   B2
# ind1    1.0  0.0
# ind2    0.0  1.0
# ind3    0.5  0.5
#
# Selecting all 3 individuals, no_selfing pairs: (1,2), (1,3), (2,3)
#   B1 midparents: 0.5, 0.75, 0.25  -> max 0.75
#   B2 midparents: 0.5, 0.25, 0.75  -> max 0.75
#   total = 1.5
#
# With selfing, self-pairs (1,1),(2,2),(3,3) lift the per-block max:
#   B1: (ind1 x ind1) = (1+1)/2 = 1.0  -> total B1 max = 1.0
#   B2: (ind2 x ind2) = (1+1)/2 = 1.0  -> total B2 max = 1.0
#   total = 2.0
make_lgebv_fitness_matrix <- function() {
  matrix(
    c(1.0, 0.0, 0.5,
      0.0, 1.0, 0.5),
    nrow = 3, ncol = 2,
    dimnames = list(paste0("ind", 1:3), paste0("B", 1:2))
  )
}

# 2-individual (2 chromosomes each), 2-block matrix for haplotype fitness unit tests.
#
#              B1   B2
# ind1_1       5.0  0.1
# ind1_2       4.0  0.1
# ind2_1       1.0  3.0
# ind2_2       1.0  4.0
#
# Selecting both individuals, the strategy controls which chromosome pairs are valid:
#
# OHS (cross-individual only: ind1 vs ind2)
#   B1: max(5+1, 5+1, 4+1, 4+1) = 6.0   B2: max(0.1+3, 0.1+4, 0.1+3, 0.1+4) = 4.1
#   total = 10.1
#
# Haploid_OHS (also allows same-individual cross-chromosome pairs)
#   adds (ind1_1, ind1_2) and (ind2_1, ind2_2)
#   B1: max now includes 5+4=9  -> max = 9.0
#   B2: max now includes 3+4=7  -> max = 7.0
#   total = 16.0
#
# OPV (also allows each chromosome paired with itself)
#   adds (ind1_1,ind1_1)=10, (ind1_2,ind1_2)=8, (ind2_1,ind2_1)=2, (ind2_2,ind2_2)=2
#   B1: max = 10.0   B2: adds (ind2_2,ind2_2)=8  -> max = 8.0
#   total = 18.0
make_haplotype_fitness_matrix <- function() {
  matrix(
    c(5.0, 4.0, 1.0, 1.0,
      0.1, 0.1, 3.0, 4.0),
    nrow = 4, ncol = 2,
    dimnames = list(
      c("ind1_1", "ind1_2", "ind2_1", "ind2_2"),
      paste0("B", 1:2)
    )
  )
}

# Minimal haploblock_obj for local_gebv_parent_selection integration tests.
# 5 individuals, 3 blocks. The GA reads Haplotype_Effect_Matrix_GA, which is m as given.
make_lgebv_obj <- function() {
  set.seed(1)
  m <- matrix(rnorm(5 * 3), nrow = 5, ncol = 3,
              dimnames = list(paste0("ind", 1:5), paste0("B", 1:3)))
  make_test_haploblock_effects(t(m), type = "local_gebv", ga = TRUE)
}

# Minimal haploblock_obj for haplotype_parent_selection integration tests.
# 4 individuals x 2 chromosomes each, 3 blocks. The GA reads Haplotype_Effect_Matrix_GA, which is m as given.
make_haplotype_obj <- function() {
  set.seed(1)
  rnames <- paste0(rep(paste0("ind", 1:4), each = 2), "_", rep(1:2, 4))
  m <- matrix(rnorm(8 * 3), nrow = 8, ncol = 3,
              dimnames = list(rnames, paste0("B", 1:3)))
  make_test_haploblock_effects(t(m), type = "haplotype", ga = TRUE)
}


# Tests: build_haplotype_row_metadata ---------------------------------------------------

test_that("build_haplotype_row_metadata parses haplotype-format row names into individual and chromosome columns", {
  m    <- make_haplotype_fitness_matrix()
  meta <- build_haplotype_row_metadata(m)

  expect_equal(meta$individual,  c("ind1", "ind1", "ind2", "ind2"))
  expect_equal(meta$chromosome,  c("1", "2", "1", "2"))
  expect_equal(meta$row,         1:4)
})


# Tests: validate_strategy ----------------------------------------------------

test_that("validate_strategy rejects an invalid localGEBV strategy", {
  expect_error(validate_strategy("bad_strategy", type = "localGEBV"))
})

test_that("validate_strategy rejects an haplotype strategy name passed to localGEBV", {
  expect_error(validate_strategy("OHS", type = "localGEBV"))
})

test_that("validate_strategy rejects an invalid haplotype strategy", {
  expect_error(validate_strategy("selfing", type = "OHS"))
})

test_that("validate_strategy accepts all valid strategies without error", {
  expect_no_error(validate_strategy("selfing",    type = "localGEBV"))
  expect_no_error(validate_strategy("no_selfing", type = "localGEBV"))
  expect_no_error(validate_strategy("OPV",        type = "Haplotype"))
  expect_no_error(validate_strategy("Haploid_OHS",     type = "Haplotype"))
  expect_no_error(validate_strategy("OHS",        type = "Haplotype"))
})


# Tests: fitness_localGEBV ----------------------------------------------------

test_that("fitness_localGEBV no_selfing scores the best midparent value per block", {
  m  <- make_lgebv_fitness_matrix()
  fn <- fitness_localGEBV(m, maximize = TRUE, strategy = "no_selfing")

  # B1 best pair: (ind1, ind3) -> (1.0+0.5)/2 = 0.75
  # B2 best pair: (ind2, ind3) -> (1.0+0.5)/2 = 0.75
  expect_equal(fn(c(1, 2, 3)), 1.5)
})

test_that("fitness_localGEBV selfing scores higher than no_selfing when self-pairing is optimal", {
  m         <- make_lgebv_fitness_matrix()
  fn_self   <- fitness_localGEBV(m, maximize = TRUE, strategy = "selfing")
  fn_noself <- fitness_localGEBV(m, maximize = TRUE, strategy = "no_selfing")

  # Self-pairs lift each block: (ind1 x ind1) -> B1 = 1.0; (ind2 x ind2) -> B2 = 1.0
  expect_equal(fn_self(c(1, 2, 3)), 2.0)
  expect_gt(fn_self(c(1, 2, 3)), fn_noself(c(1, 2, 3)))
})


# Tests: fitness_OHS ----------------------------------------------------------

test_that("fitness_haplotype OHS only scores cross-individual chromosome pairs", {
  m    <- make_haplotype_fitness_matrix()
  meta <- build_haplotype_row_metadata(m)
  fn   <- fitness_haplotype(m, meta,  maximize = TRUE, strategy = "OHS")

  # B1 best cross-pair: ind1_1 + ind2_2 = 5+1 = 6.0
  # B2 best cross-pair: ind1_2 + ind2_2 = 0.1+4 = 4.1
  expect_equal(fn(c(1, 2)), 10.1)
})

test_that("fitness_haplotype hybrid allows same-individual cross-chromosome pairs", {
  m    <- make_haplotype_fitness_matrix()
  meta <- build_haplotype_row_metadata(m)
  fn   <- fitness_haplotype(m, meta, maximize = TRUE, strategy = "Haploid_OHS")

  # B1 best pair: ind1_1 + ind1_2 = 5+4 = 9.0 (same individual, different chromosomes)
  # B2 best pair: ind2_1 + ind2_2 = 3+4 = 7.0
  expect_equal(fn(c(1, 2)), 16.0)
})

test_that("fitness_haplotype OPV allows a chromosome paired with itself", {
  m    <- make_haplotype_fitness_matrix()
  meta <- build_haplotype_row_metadata(m)
  fn   <- fitness_haplotype(m, meta, maximize = TRUE, strategy = "OPV")

  # B1 best pair: ind1_1 x ind1_1 = 5+5 = 10.0
  # B2 best pair: ind2_2 x ind2_2 = 4+4 = 8.0
  expect_equal(fn(c(1, 2)), 18.0)
})

test_that("fitness_haplotype scores increase from most to least restrictive strategy", {
  m    <- make_haplotype_fitness_matrix()
  meta <- build_haplotype_row_metadata(m)

  no_self    <- fitness_haplotype(m, meta, maximize = TRUE, "OHS")(c(1, 2))
  self_cross <- fitness_haplotype(m, meta, maximize = TRUE, "Haploid_OHS")(c(1, 2))
  self_all   <- fitness_haplotype(m, meta, maximize = TRUE, "OPV")(c(1, 2))

  expect_lt(no_self, self_cross)
  expect_lt(self_cross, self_all)
})


# Tests: fitness_localGEBV vs fitness_haplotype -------------------------------------

test_that("fitness_haplotype scores exactly double fitness_localGEBV when chromosomes duplicate individual values", {
  m_lgebv <- make_lgebv_fitness_matrix()

  # haplotype version: expand each individual into 2 identical chromosomes
  m_haplotype <- m_lgebv[rep(seq_len(nrow(m_lgebv)), each = 2), ]
  rownames(m_haplotype) <- paste0(rep(rownames(m_lgebv), each = 2), "_", rep(1:2, nrow(m_lgebv)))
  meta_haplotype <- build_haplotype_row_metadata(m_haplotype)

  fn_lgebv <- fitness_localGEBV(m_lgebv, maximize = TRUE, strategy = "no_selfing")
  fn_haplotype   <- fitness_haplotype(m_haplotype, meta_haplotype, maximize = TRUE, strategy = "OHS")

  # localGEBV uses (a+b)/2; haplotype uses a+b — so haplotype total = localGEBV total * 2
  expect_equal(fn_haplotype(c(1, 2, 3)), fn_lgebv(c(1, 2, 3)) * 2)
})


# Tests: local_gebv_parent_selection ------------------------------------------

test_that("local_gebv_parent_selection returns correct list structure", {
  obj <- make_lgebv_obj()

  set.seed(42)
  result <- local_gebv_parent_selection(
    haploblock_obj = obj,
    strategy       = "no_selfing",
    n_founders     = 3,
    popSize        = 20,
    maxiter        = 50,
    run            = 10,
    maximize       = TRUE,
    monitor        = FALSE
  )

  expect_named(result, c("GA", "selected_founders"))
  expect_named(result$selected_founders, c("indices", "individuals"))
  expect_equal(nrow(result$selected_founders), 3)
  expect_true(all(result$selected_founders$indices %in% 1:5))
  expect_true(all(result$selected_founders$individuals %in% paste0("ind", 1:5)))
})

test_that("local_gebv_parent_selection runs without error for the selfing strategy", {
  obj <- make_lgebv_obj()

  set.seed(42)
  expect_no_error(
    local_gebv_parent_selection(
      haploblock_obj = obj,
      strategy       = "selfing",
      n_founders     = 3,
      popSize        = 20,
      maxiter        = 50,
      run            = 10,
      maximize       = TRUE,
      monitor        = FALSE
    )
  )
})


# Tests: haplotype_parent_selection -------------------------------------------------

test_that("haplotype_parent_selection returns correct list structure with individual-level indices", {
  obj <- make_haplotype_obj()

  set.seed(42)
  result <- haplotype_parent_selection(
    haploblock_obj = obj,
    strategy       = "OHS",
    n_founders     = 3,
    popSize        = 20,
    maxiter        = 50,
    run            = 10,
    maximize       = TRUE,
    monitor        = FALSE
  )

  expect_named(result, c("GA", "selected_founders"))
  expect_named(result$selected_founders, c("indices", "individuals"))
  expect_equal(nrow(result$selected_founders), 3)
  # Indices refer to unique individuals (1-4), not chromosome rows (1-8)
  expect_true(all(result$selected_founders$indices %in% 1:4))
  expect_true(all(result$selected_founders$individuals %in% paste0("ind", 1:4)))
})

test_that("haplotype_parent_selection runs without error for all three strategies", {
  obj <- make_haplotype_obj()

  for (strat in c("OPV",
                  "Haploid_OHS",
                  "OHS")) {
    set.seed(42)
    expect_no_error(
      haplotype_parent_selection(
        haploblock_obj = obj,
        strategy       = strat,
        n_founders     = 3,
        popSize        = 20,
        maxiter        = 50,
        run            = 10,
        maximize       = TRUE,
        monitor        = FALSE
      )
    )
  }
})


# Tests: progress reporting ---------------------------------------------------

# Run body and keep every progress update it signals, with the amount and message it ticked with
collect_updates <- function(body) {
  updates <- list()
  withCallingHandlers(body(), progression = function(c) {
    if (identical(c$type, "update")) {
      updates[[length(updates) + 1L]] <<- list(amount = c$amount, message = c$message)
    }
  })
  updates
}

run_lgebv_selection <- function(maxiter = 50, run = 5, monitor = FALSE) {
  set.seed(42)
  local_gebv_parent_selection(
    haploblock_obj = make_lgebv_obj(),
    strategy       = "no_selfing",
    n_founders     = 3,
    popSize        = 20,
    maxiter        = maxiter,
    run            = run,
    monitor        = monitor
  )
}

test_that("custom_monitor summarises a generation on the scale the user asked for", {
  obj <- methods::new("ga", call = quote(f()), type = "real-valued", fitness = c(-1, -2, -3))

  expect_equal(custom_monitor(obj, maximize = TRUE),  "Best = -1.000 | Mean = -2.000")
  # Minimising flips the sign for the GA, so the summary flips it back
  expect_equal(custom_monitor(obj, maximize = FALSE), "Best = 1.000 | Mean = 2.000")
})

test_that("parent selection reports its step, ticking through to maxiter", {
  events <- with_machine_logging(function() run_lgebv_selection(maxiter = 50))
  ticks <- Filter(function(e) identical(e$event, "progress"), events)

  expect_equal(kinds(events)[1], "step_started")
  expect_equal(steps(events)[1], "local_gebv_parent_selection")
  expect_equal(events[[length(events)]]$event, "step_finished")
  expect_equal(events[[length(events)]]$status, "succeeded")

  expect_gt(length(ticks), 0)
  for (tick in ticks) expect_equal(tick$step, "local_gebv_parent_selection")
  expect_equal(ticks[[length(ticks)]]$current, 50)
  expect_equal(ticks[[length(ticks)]]$total, 50)
})

test_that("a GA that stops early still ticks the full maxiter", {
  updates <- NULL
  result <- NULL
  with_machine_logging(function() {
    updates <<- collect_updates(function() result <<- run_lgebv_selection(maxiter = 500, run = 5))
  })

  # Five individuals choose three founders, so the best is found long before 500 iterations
  expect_lt(result$GA@iter, 500)
  amounts <- vapply(updates, function(u) u$amount, numeric(1))
  expect_equal(sum(amounts), 500)
  # One tick per iteration, then one more covering the iterations that never ran. Sorted
  # because with_progress() holds conditions back, so they can reach this handler out of order
  expect_equal(sort(amounts), sort(c(rep(1, result$GA@iter), 500 - result$GA@iter)))
})

test_that("monitor = TRUE carries the fitness summary on the bar when a bar is drawn", {
  # Ticks still need to be signalled, so machine logging stays on and only the bar is faked
  local_mocked_bindings(progress_drawn = function() TRUE)
  # Wide enough that the status is not cut back to fit
  old <- options(cli.width = 200)
  on.exit(options(old), add = TRUE)
  updates <- NULL
  out <- NULL
  with_machine_logging(function() {
    out <<- capture.output(updates <<- collect_updates(function() run_lgebv_selection(monitor = TRUE)))
  })

  expect_length(out, 0)
  messages <- unlist(lapply(updates, function(u) u$message))
  expect_true(any(grepl("^Iter [0-9]+ \\| Stall [0-9]+/4 \\| Best = -?[0-9.]+ \\| Mean = -?[0-9.]+ \\| SD = [0-9.]+$", messages)))
})

test_that("monitor = TRUE prints the fitness summary when no bar is drawn", {
  # Machine logging draws no bar, so the line goes to stdout as it did before progress reporting
  updates <- NULL
  out <- NULL
  result <- NULL
  with_machine_logging(function() {
    out <<- capture.output(updates <<- collect_updates(function() result <<- run_lgebv_selection(monitor = TRUE)))
  })

  expect_length(out, result$GA@iter)
  expect_match(out[1], "^Iter    1 \\| Best = -?[0-9.]+ \\| Mean = -?[0-9.]+ \\| SD = [0-9.]+$")
  expect_length(unlist(lapply(updates, function(u) u$message)), 0)
})

test_that("monitor = TRUE prints in a batch run, where progressr is switched off", {
  old <- options(progressr.enable = FALSE)
  on.exit(options(old), add = TRUE)
  result <- NULL

  out <- capture.output(result <- run_lgebv_selection(monitor = TRUE))

  expect_length(out, result$GA@iter)
})

# A ga object part way through a run, with each generation's best fitness
ga_at <- function(best) {
  methods::new("ga", call = quote(f()), type = "real-valued", fitness = c(1, 2),
               iter = length(best), summary = cbind(max = best, mean = best))
}

test_that("ga_stall counts the generations since the best fitness last improved", {
  # Improved this generation
  expect_identical(ga_stall(ga_at(c(1, 2, 3))), 0L)
  # Best found at generation 2, now generation 5
  expect_identical(ga_stall(ga_at(c(1, 3, 3, 3, 3))), 3L)
  # Never improved after the first generation
  expect_identical(ga_stall(ga_at(c(5, 5, 5, 5))), 3L)
  # A generation only rounding noise above the best is not an improvement
  expect_identical(ga_stall(ga_at(c(1, 3, 3 + 1e-12, 3))), 2L)
  # A real improvement, however small, is
  expect_identical(ga_stall(ga_at(c(1, 3, 3 + 1e-6, 3 + 1e-6))), 1L)
})

test_that("ga_stall counts a generation with no fitness as one without improvement", {
  expect_identical(ga_stall(ga_at(c(1, NA, 3, NA, 3))), 2L)
  expect_identical(ga_stall(ga_at(c(NA, NA, 3))), 0L)
  # Nothing to count from: no generations yet, or none with a fitness
  expect_identical(ga_stall(ga_at(numeric())), 0L)
  expect_identical(ga_stall(ga_at(c(NA_real_, NA_real_))), 0L)
})

test_that("ga_stall is one below GA's own run count, so it reaches run - 1 when GA stops", {
  for (best in list(c(1, 2, 3), c(1, 3, 3, 3, 3), c(5, 5, 5, 5), c(1, 2, 2, 4, 4, 4))) {
    expect_equal(ga_stall(ga_at(best)), GA:::garun(best) - 1, info = paste(best, collapse = " "))
  }

  # A run that stops early, on its own, ends on run - 1
  result <- run_lgebv_selection(maxiter = 200, run = 5)
  expect_lt(result$GA@iter, 200)
  expect_identical(ga_stall(result$GA), 4L)
})

test_that("ga_status carries iter and stall, and drops fields to fit the width", {
  obj <- methods::new("ga", call = quote(f()), type = "real-valued", fitness = c(-1, -2, -3),
                      iter = 7, summary = cbind(max = rep(-1, 7), mean = rep(-2, 7)))

  full <- ga_status(obj, maximize = TRUE, run = 50)
  expect_equal(full, "Iter 7 | Stall 6/49 | Best = -1.000 | Mean = -2.000 | SD = 1.000")
  expect_equal(ga_status(obj, run = 50, width = nchar(full) - 1),
               "Iter 7 | Stall 6/49 | Best = -1.000 | Mean = -2.000")
  expect_equal(ga_status(obj, run = 50, width = 40), "Iter 7 | Best = -1.000 | Mean = -2.000")
  expect_equal(ga_status(obj, run = 50, width = 0), "Iter 7 | Best = -1.000")
})

test_that("the printed SD stays positive when minimising", {
  obj <- methods::new("ga", call = quote(f()), type = "real-valued", fitness = c(-1, -2, -3))

  expect_match(custom_monitor(obj, maximize = FALSE, sd = TRUE), "SD = 1.000$")
})

test_that("monitor = FALSE ticks without a fitness summary", {
  updates <- NULL
  with_machine_logging(function() {
    updates <<- collect_updates(function() run_lgebv_selection(monitor = FALSE))
  })

  expect_gt(length(updates), 0)
  expect_length(unlist(lapply(updates, function(u) u$message)), 0)
})

test_that("haplotype parent selection reports its own step", {
  events <- with_machine_logging(function() {
    set.seed(42)
    haplotype_parent_selection(make_haplotype_obj(), strategy = "OHS", n_founders = 3,
                               popSize = 20, maxiter = 20, run = 5, monitor = FALSE)
  })

  expect_equal(unique(steps(events)), "haplotype_parent_selection")
  expect_equal(events[[length(events)]]$status, "succeeded")
})

test_that("each generation's fitness is reported as a metric, on the user's scale", {
  result <- NULL
  events <- with_machine_logging(function() result <<- run_lgebv_selection(maxiter = 30))
  metrics <- Filter(function(e) identical(e$event, "metric"), events)

  # One per generation the GA actually ran, whether or not monitor is on
  expect_length(metrics, result$GA@iter)
  expect_equal(unique(vapply(metrics, function(e) e$name, character(1))), "ga_generation")
  expect_equal(vapply(metrics, function(e) e$values$iter, numeric(1)), seq_len(result$GA@iter))
  last <- metrics[[length(metrics)]]$values
  expect_equal(last$best, max(result$GA@fitness, na.rm = TRUE))
  expect_true(all(c("mean", "sd") %in% names(last)))
})
