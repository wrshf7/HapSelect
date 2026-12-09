# Tests: GA vs truncation selection simulation ----------------------------------------
#
# localGEBV_vs_TS_simulation() and Haplotype_vs_TS_simulation() pick truncation-selection (TS)
# parents by GEBV, hand both sets of parents to genomicSimulation, and summarise the
# simulated breeding values. The helpers are tested on their own, and the entry points run
# end to end on a small population with the real genomicSimulation.

# 12 markers on 2 chromosomes and 15 individuals. The PCA plot takes the first 10 principal
# components, so the population needs at least 10 of each.
sim_map <- function() {
  data.frame(SNP = paste0("m", 1:12), Chromosome = rep(1:2, each = 6),
             Position = rep(1:6 * 1000, 2), stringsAsFactors = FALSE)
}

sim_geno <- function() {
  set.seed(11)
  geno <- sim_map()
  for (i in 1:15) geno[[paste0("ind", i)]] <- sample(0:2, 12, replace = TRUE)
  geno
}

sim_geno_phased <- function() {
  set.seed(12)
  geno <- sim_map()
  for (i in 1:15) {
    geno[[paste0("ind", i, "_1")]] <- sample(0:1, 12, replace = TRUE)
    geno[[paste0("ind", i, "_2")]] <- sample(0:1, 12, replace = TRUE)
  }
  geno
}

sim_effects <- function() {
  set.seed(13)
  data.frame(SNP = paste0("m", 1:12), Effect = rnorm(12), stringsAsFactors = FALSE)
}

sim_ga_output <- function(indices = c(2, 5, 9)) {
  list(selected_founders = data.frame(indices = indices, individuals = paste0("ind", indices)))
}

# GEBV of each individual from mean-centred dosages, as truncation selection ranks them
expected_gebv <- function(dosages, effects) {
  centred <- sweep(dosages, 1, rowMeans(dosages))
  drop(t(centred) %*% effects$Effect)
}


# check_geno_marker_compatibility ------------------------------------------------------

test_that("matching marker sets pass, whatever their order", {
  geno <- sim_geno()
  effects <- sim_effects()[12:1, ]

  expect_silent(check_geno_marker_compatibility(geno, effects, sim_map()))
})

test_that("marker IDs that are not text are coerced, with a warning naming the input", {
  geno <- sim_geno()
  geno$SNP <- factor(geno$SNP)
  effects <- sim_effects()
  effects$SNP <- factor(effects$SNP)
  map <- sim_map()
  map$SNP <- factor(map$SNP)

  expect_warning(check_geno_marker_compatibility(geno, sim_effects(), sim_map()), "first column of geno")
  expect_warning(check_geno_marker_compatibility(sim_geno(), effects, sim_map()), "marker_effects\\$SNP")
  expect_warning(check_geno_marker_compatibility(sim_geno(), sim_effects(), map), "map\\$SNP")
})

test_that("missing, repeated or mismatched marker IDs are rejected, naming the input", {
  with_id <- function(df, i, value) {
    df[[1]][i] <- value
    df
  }

  expect_error(check_geno_marker_compatibility(with_id(sim_geno(), 1, NA), sim_effects(), sim_map()),
               "Missing values found in geno")
  expect_error(check_geno_marker_compatibility(sim_geno(), with_id(sim_effects(), 1, NA), sim_map()),
               "Missing values found in marker_effects")
  expect_error(check_geno_marker_compatibility(sim_geno(), sim_effects(), with_id(sim_map(), 1, NA)),
               "Missing values found in map")

  expect_error(check_geno_marker_compatibility(with_id(sim_geno(), 1, "m2"), sim_effects(), sim_map()),
               "Duplicate marker IDs found in geno")
  expect_error(check_geno_marker_compatibility(sim_geno(), with_id(sim_effects(), 1, "m2"), sim_map()),
               "Duplicate marker IDs found in marker_effects")
  expect_error(check_geno_marker_compatibility(sim_geno(), sim_effects(), with_id(sim_map(), 1, "m2")),
               "Duplicate marker IDs found in map")

  expect_error(check_geno_marker_compatibility(sim_geno(), with_id(sim_effects(), 1, "other"), sim_map()),
               "Mismatch between geno, marker_effects, and map")
  expect_error(check_geno_marker_compatibility(sim_geno(), sim_effects(), with_id(sim_map(), 1, "other")),
               "Mismatch between geno, marker_effects, and map")
})


# Preparing genotypes for genomicSimulation -------------------------------------------

test_that("phased alleles are written as genomicSimulation's two-letter genotypes", {
  expect_equal(encode_phased_haplotypes(c(0, 0, 1, 1), c(0, 1, 0, 1)), c("TT", "TA", "AT", "AA"))
})

test_that("haplotypes of different lengths are rejected", {
  expect_error(encode_phased_haplotypes(c(0, 1), 0), "same length")
})

test_that("a genotype missing from both haplotypes becomes a heterozygote of either phase", {
  set.seed(1)
  encoded <- encode_phased_haplotypes(rep(NA, 50), rep(NA, 50))

  expect_true(all(encoded %in% c("AT", "TA")))
  # Both phases are drawn, rather than always the same one
  expect_setequal(unique(encoded), c("AT", "TA"))
})

test_that("prepare_phased_inputs gives one column of genotypes per individual", {
  geno <- sim_geno_phased()

  phased <- prepare_phased_inputs(geno)

  expect_equal(colnames(phased), paste0("ind", 1:15))
  expect_equal(nrow(phased), 12)
  expect_equal(phased[, "ind3"], encode_phased_haplotypes(geno$ind3_1, geno$ind3_2))
})

test_that("prepare_phased_dosage_inputs sums each individual's haplotypes, keeping gaps", {
  geno <- sim_geno_phased()
  geno$ind1_2[4] <- NA

  dosage <- prepare_phased_dosage_inputs(geno)

  expect_equal(dimnames(dosage), list(geno$SNP, paste0("ind", 1:15)))
  expect_equal(unname(dosage[, "ind2"]), geno$ind2_1 + geno$ind2_2)
  expect_true(is.na(dosage["m4", "ind1"]))
})

test_that("prepare_dosage_inputs puts individuals in rows and fills gaps as heterozygotes", {
  geno <- sim_geno()
  geno$ind1[2] <- NA

  dosage <- prepare_dosage_inputs(geno)

  expect_equal(dimnames(dosage), list(paste0("ind", 1:15), geno$SNP))
  expect_equal(dosage["ind3", ], setNames(geno$ind3, geno$SNP))
  expect_equal(dosage["ind1", "m2"], 1)
})


# Simulation files -----------------------------------------------------------------------

test_that("the simulation's files are written to the temporary directory and removed after", {
  ga <- data.frame(ID = "a", m1 = 1)
  ts <- data.frame(ID = "b", m1 = 2)
  map <- data.frame(chr = 1, marker = "m1", pos = 0)
  effects <- data.frame(marker = "m1", allele = "A", eff = 0.5)

  files <- write_sim_files(ga, ts, map, effects, "testtag")

  expect_named(files, c("map_file_name", "geno_GA_file_name", "geno_TS_file_name", "marker_eff_file_name"))
  expect_true(all(file.exists(files)))
  expect_equal(normalizePath(unique(dirname(files))), normalizePath(tempdir()))
  expect_true(all(grepl("testtag", files, fixed = TRUE)))
  expect_equal(read.table(files[["geno_TS_file_name"]], header = TRUE, sep = "\t"), ts)
  expect_equal(read.table(files[["marker_eff_file_name"]], header = TRUE), effects)

  delete_sim_files(files)
  expect_false(any(file.exists(files)))
})


# Simulating generations ------------------------------------------------------------------

# genomicSimulation replaced by stand-ins that record how parents were picked. Each
# generation's population has a mean GEBV one above the last.
local_recording_simulation <- function(env = parent.frame()) {
  calls <- new.env()
  calls$low_score_best <- logical()
  calls$number <- integer()
  calls$deleted <- 0L
  gen <- 0
  local_mocked_bindings(
    see.GEBVs = function(group) {
      gen <<- gen + 1
      c(gen - 0.5, gen + 0.5)
    },
    break.group.by.GEBV = function(group, number, low.score.best) {
      calls$low_score_best <- c(calls$low_score_best, low.score.best)
      calls$number <- c(calls$number, number)
      2L
    },
    make.random.crosses = function(...) 3L,
    delete.group = function(...) calls$deleted <- calls$deleted + 1L,
    .package = "genomicSimulation",
    .env = env
  )
  calls
}

test_that("sim_gens records each generation's mean breeding value", {
  local_recording_simulation()

  expect_equal(sim_gens(num_gen = 4, init = NULL, num_parents = 3, num_cross_per_gen = 10,
                        current_pop = 1L, maximize = TRUE),
               c(1, 2, 3, 4))
})

test_that("sim_gens keeps the best parents each generation, low scores when minimising", {
  calls <- local_recording_simulation()
  sim_gens(num_gen = 3, init = NULL, num_parents = 5, num_cross_per_gen = 10,
           current_pop = 1L, maximize = TRUE)
  expect_equal(calls$low_score_best, c(FALSE, FALSE, FALSE))
  expect_equal(calls$number, c(5, 5, 5))

  calls <- local_recording_simulation()
  sim_gens(num_gen = 2, init = NULL, num_parents = 5, num_cross_per_gen = 10,
           current_pop = 1L, maximize = FALSE)
  expect_equal(calls$low_score_best, c(TRUE, TRUE))
})

test_that("sim_gens deletes every group it made", {
  calls <- local_recording_simulation()
  sim_gens(num_gen = 3, init = NULL, num_parents = 5, num_cross_per_gen = 10,
           current_pop = 1L, maximize = TRUE)

  # The selected parents each generation, then the last population
  expect_equal(calls$deleted, 4L)
})


# Plots ------------------------------------------------------------------------------------

test_that("the trajectory plot draws each method's mean with its standard error", {
  summary_df <- data.frame(method = rep(c("GA", "TS"), each = 3), gen = rep(1:3, 2),
                           mean = 1:6, se = 0.1)

  plot <- generate_sim_traject_plot(summary_df, c("green", "orange"))

  line <- ggplot2::layer_data(plot, 1)
  ribbon <- ggplot2::layer_data(plot, 2)
  expect_equal(sort(unique(line$colour)), sort(c("green", "orange")))
  expect_equal(ribbon$ymax - ribbon$ymin, rep(0.2, 6))
})

test_that("the PCA plot labels GA, TS, overlapping and other individuals", {
  geno <- sim_geno()
  centred <- t(center_genotypes(geno)[, -(1:3)])

  pca <- generate_selection_pca_plot(centred, GA_parents_indices = c(1, 2, 3), TS_indices = c(3, 4),
                                     colors = c("green", "orange", "purple", "grey"),
                                     alpha = c(1, 1, 1, 0.5))

  expect_equal(as.character(pca$PCA_df$group[1:5]), c("GA", "GA", "Both", "TS", "Not Selected"))
  expect_equal(levels(pca$PCA_df$group), c("Not Selected", "TS", "GA", "Both"))
  expect_equal(pca$PCA_df$accession, paste0("ind", 1:15))
  expect_match(pca$PCA_plot$labels$x, "^PC1 \\([0-9.]+%\\)$")
})


# Entry points: input checks -----------------------------------------------------------------

test_that("both simulations reject bad settings before simulating anything", {
  local_mocked_bindings(run_basic_simulation = function(...) stop("should not have simulated"))
  local_quiet_progress()

  entries <- list(
    localGEBV = function(...) localGEBV_vs_TS_simulation(sim_ga_output(), sim_geno(), sim_effects(), sim_map(), ...),
    haplotype = function(...) Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), sim_effects(), sim_map(), ...)
  )

  for (run in entries) {
    expect_error(run(num_cross_per_gen = c(10, 20)), "num_cross_per_gen")
    expect_error(run(num_cross_per_gen = NA), "num_cross_per_gen")
    expect_error(run(num_gen = c(1, 2)), "num_gen")
    expect_error(run(num_gen = NA), "num_gen")
    expect_error(run(maximize = NA), "maximize argument")
    expect_error(run(maximize = "yes"), "maximize argument")
    expect_error(run(colors = c("green", "red")), "4 valid R colors")
    expect_error(run(colors = c("green", "red", "blue", "notacolour")), "4 valid R colors")
    expect_error(run(alpha = c(1, 1, 1)), "alpha must contain 4")
    expect_error(run(alpha = c(1, 1, 1, 2)), "alpha must contain 4")
  }
})

test_that("both simulations reject marker sets that do not match", {
  local_quiet_progress()
  effects <- sim_effects()[-1, ]

  expect_error(localGEBV_vs_TS_simulation(sim_ga_output(), sim_geno(), effects, sim_map()), "Mismatch")
  expect_error(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), effects, sim_map()), "Mismatch")
})

test_that("the haplotype simulation rejects a genetic map of the wrong length", {
  local_quiet_progress()
  local_mocked_bindings(run_basic_simulation = function(...) stop("should not have simulated"))

  expect_error(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), sim_effects(), sim_map(),
                                          genetic_map_position = 1:3),
               "genetic_map_position vector must be the same length")
})


# Entry points: real runs ----------------------------------------------------------------------

run_quietly <- function(expr) {
  utils::capture.output(result <- suppressWarnings(expr))
  result
}

# Like run_quietly(), but lets warnings through for the test to check
run_quietly_keep_warnings <- function(expr) {
  utils::capture.output(result <- expr)
  result
}

test_that("localGEBV_vs_TS_simulation picks the top-GEBV individuals as TS parents", {
  local_quiet_progress()
  geno <- sim_geno()
  effects <- sim_effects()
  set.seed(1)

  result <- run_quietly(localGEBV_vs_TS_simulation(sim_ga_output(), geno, effects, sim_map(),
                                                   num_gen = 3, num_sim_reps = 2, num_cross_per_gen = 20))

  expect_named(result, c("Simulation_Plot", "PCA_Plot", "Simulation_Summary", "PCA_df"))

  gebv <- expected_gebv(as.matrix(geno[, -(1:3)]), effects)
  top <- names(sort(gebv, decreasing = TRUE))[1:3]
  groups <- setNames(as.character(result$PCA_df$group), result$PCA_df$accession)
  expect_setequal(names(groups)[groups %in% c("TS", "Both")], top)
  expect_setequal(names(groups)[groups %in% c("GA", "Both")], c("ind2", "ind5", "ind9"))

  summary_df <- result$Simulation_Summary
  expect_equal(nrow(summary_df), 2 * 3)
  expect_setequal(summary_df$method, c("GA", "TS"))
  expect_equal(sort(unique(summary_df$gen)), 1:3)
  expect_false(anyNA(summary_df$mean))
})

test_that("localGEBV_vs_TS_simulation picks the lowest-GEBV individuals when minimising", {
  local_quiet_progress()
  geno <- sim_geno()
  effects <- sim_effects()
  set.seed(1)

  result <- run_quietly(localGEBV_vs_TS_simulation(sim_ga_output(), geno, effects, sim_map(),
                                                   num_gen = 2, num_sim_reps = 1, num_cross_per_gen = 20,
                                                   maximize = FALSE))

  gebv <- expected_gebv(as.matrix(geno[, -(1:3)]), effects)
  bottom <- names(sort(gebv))[1:3]
  groups <- setNames(as.character(result$PCA_df$group), result$PCA_df$accession)
  expect_setequal(names(groups)[groups %in% c("TS", "Both")], bottom)
})

test_that("localGEBV_vs_TS_simulation can leave out the PCA", {
  local_quiet_progress()
  set.seed(1)

  result <- run_quietly(localGEBV_vs_TS_simulation(sim_ga_output(), sim_geno(), sim_effects(), sim_map(),
                                                   num_gen = 2, num_sim_reps = 1, num_cross_per_gen = 20,
                                                   PCA = FALSE))

  expect_named(result, c("Simulation_Plot", "Simulation_Summary"))
})

test_that("Haplotype_vs_TS_simulation picks the top-GEBV individuals as TS parents", {
  local_quiet_progress()
  geno <- sim_geno_phased()
  effects <- sim_effects()
  set.seed(1)

  result <- run_quietly(Haplotype_vs_TS_simulation(sim_ga_output(), geno, effects, sim_map(),
                                                   num_gen = 3, num_sim_reps = 2, num_cross_per_gen = 20))

  expect_named(result, c("Simulation_Plot", "PCA_Plot", "Simulation_Summary", "PCA_df"))

  dosage <- prepare_phased_dosage_inputs(geno)
  gebv <- expected_gebv(dosage, effects)
  top <- names(sort(gebv, decreasing = TRUE))[1:3]
  groups <- setNames(as.character(result$PCA_df$group), result$PCA_df$accession)
  expect_setequal(names(groups)[groups %in% c("TS", "Both")], top)
  expect_setequal(names(groups)[groups %in% c("GA", "Both")], c("ind2", "ind5", "ind9"))

  expect_equal(nrow(result$Simulation_Summary), 2 * 3)
})

test_that("Haplotype_vs_TS_simulation accepts a genetic map of its own", {
  local_quiet_progress()
  set.seed(1)

  result <- run_quietly(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), sim_effects(), sim_map(),
                                                   genetic_map_position = rep(seq(0, 50, by = 10), 2),
                                                   num_gen = 2, num_sim_reps = 1, num_cross_per_gen = 20,
                                                   PCA = FALSE))

  expect_named(result, c("Simulation_Plot", "Simulation_Summary"))
})


# Fixed bugs ------------------------------------------------------------------------------------

test_that("the GEBV genotype matrix centres each marker, or fills gaps with its mean", {
  geno <- data.frame(SNP = c("m1", "m2"), Chromosome = 1, Position = c(1, 2),
                     a = c(0, 2), b = c(2, NA), c = c(1, 0))

  centred <- gebv_genotype_matrix(geno, mean_adjust = TRUE)
  raw <- gebv_genotype_matrix(geno, mean_adjust = FALSE)

  expect_equal(dimnames(centred), list(c("a", "b", "c"), c("m1", "m2")))
  # m1 has mean 1; m2 has mean 1 over the two observed, and the gap is centred to 0
  expect_equal(unname(centred), matrix(c(-1, 1, 0, 1, 0, -1), 3))
  # Without centring the dosages stay as they are, and the gap takes the marker's mean
  expect_equal(unname(raw), matrix(c(0, 2, 1, 2, 1, 0), 3))
})

test_that("both simulations run with mean_adjust = FALSE, ranking on uncentred GEBVs", {
  local_quiet_progress()
  geno <- sim_geno()
  geno$ind4[3] <- NA
  effects <- sim_effects()
  set.seed(1)

  result <- run_quietly(localGEBV_vs_TS_simulation(sim_ga_output(), geno, effects, sim_map(),
                                                   num_gen = 2, num_sim_reps = 1, num_cross_per_gen = 20,
                                                   mean_adjust = FALSE))

  dosages <- as.matrix(geno[, -(1:3)])
  dosages[3, "ind4"] <- mean(dosages[3, ], na.rm = TRUE)
  gebv <- drop(t(dosages) %*% effects$Effect)
  top <- names(sort(gebv, decreasing = TRUE))[1:3]
  groups <- setNames(as.character(result$PCA_df$group), result$PCA_df$accession)
  expect_setequal(names(groups)[groups %in% c("TS", "Both")], top)

  phased <- run_quietly(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), effects, sim_map(),
                                                   num_gen = 2, num_sim_reps = 1, num_cross_per_gen = 20,
                                                   mean_adjust = FALSE))
  gebv <- drop(t(prepare_phased_dosage_inputs(sim_geno_phased())) %*% effects$Effect)
  top <- names(sort(gebv, decreasing = TRUE))[1:3]
  groups <- setNames(as.character(phased$PCA_df$group), phased$PCA_df$accession)
  expect_setequal(names(groups)[groups %in% c("TS", "Both")], top)
})

test_that("the haplotype simulation puts marker effects in the genotypes' order", {
  local_quiet_progress()
  # What would be written for genomicSimulation, for effects in either order
  written <- function(effects) {
    seen <- NULL
    local_mocked_bindings(write_sim_files = function(GA_geno, TS_geno, map, marker_effects, temp_string) {
      seen <<- list(TS_geno = TS_geno, marker_effects = marker_effects)
      stop("captured")
    })
    try(run_quietly(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), effects, sim_map(),
                                               PCA = FALSE)), silent = TRUE)
    seen
  }

  in_order <- written(sim_effects())
  reversed <- written(sim_effects()[12:1, ])

  expect_equal(reversed$marker_effects$marker, sim_geno_phased()[[1]])
  expect_equal(unname(as.matrix(reversed$marker_effects)), unname(as.matrix(in_order$marker_effects)))
  # The truncation parents are chosen by GEBVs from correctly matched effects
  expect_equal(reversed$TS_geno, in_order$TS_geno)
})

test_that("both simulations keep as many parents each generation as they were given", {
  local_quiet_progress()
  seen <- list()
  local_mocked_bindings(run_basic_simulation = function(temp_files, num_gen, num_sim_reps, num_cross_per_gen,
                                                        num_GA_parents, num_TS_parents, maximize) {
    seen[[length(seen) + 1]] <<- c(num_GA_parents, num_TS_parents)
    data.frame(method = c("GA", "TS"), gen = 1, mean = 0, se = 0)
  })

  run_quietly(localGEBV_vs_TS_simulation(sim_ga_output(), sim_geno(), sim_effects(), sim_map(), PCA = FALSE))
  run_quietly(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), sim_effects(), sim_map(), PCA = FALSE))
  run_quietly(Haplotype_vs_TS_simulation(sim_ga_output(), sim_geno_phased(), sim_effects(), sim_map(),
                                         num_TS_parents = 5, PCA = FALSE))

  expect_equal(seen, list(c(3, 3), c(3, 3), c(3, 5)))
})

test_that("the PCA skips markers that never vary", {
  geno <- sim_geno()
  geno[3, -(1:3)] <- 1
  m <- gebv_genotype_matrix(geno, mean_adjust = TRUE)

  pca <- generate_selection_pca_plot(m, 1:3, 4:6, c("green", "orange", "purple", "grey"), c(1, 1, 1, 0.5))

  expect_equal(ncol(pca$PCA_df), 1 + 10 + 1)
})

test_that("a population too small for 10 components still gets a PCA, with fewer", {
  m <- gebv_genotype_matrix(sim_geno()[, 1:9], mean_adjust = TRUE)

  pca <- generate_selection_pca_plot(m, 1:2, 3:4, c("green", "orange", "purple", "grey"), c(1, 1, 1, 0.5))

  expect_equal(nrow(pca$PCA_df), 6)
  expect_true(all(c("PC1", "PC2") %in% names(pca$PCA_df)))
  expect_false("PC7" %in% names(pca$PCA_df))
})

test_that("a population with too little variation skips the PCA with a warning, not a crash", {
  m <- gebv_genotype_matrix(sim_geno()[, 1:5], mean_adjust = TRUE)

  expect_warning(pca <- generate_selection_pca_plot(m, 1, 2, c("green", "orange", "purple", "grey"),
                                                    c(1, 1, 1, 0.5)),
                 "PCA plot was skipped")
  expect_null(pca)
})

test_that("a simulation on a small population still returns its results", {
  local_quiet_progress()
  local_mocked_bindings(run_basic_simulation = function(...) data.frame(method = c("GA", "TS"), gen = 1, mean = 0, se = 0))
  geno <- sim_geno()[, 1:5]

  expect_warning(result <- run_quietly_keep_warnings(
    localGEBV_vs_TS_simulation(sim_ga_output(1), geno, sim_effects(), sim_map())), "PCA plot was skipped")

  expect_named(result, c("Simulation_Plot", "PCA_Plot", "Simulation_Summary", "PCA_df"))
  expect_null(result$PCA_Plot)
  expect_s3_class(result$Simulation_Summary, "data.frame")
})

test_that("a known allele is kept when only the other haplotype is missing", {
  set.seed(2)
  first_known <- encode_phased_haplotypes(rep(1, 40), rep(NA, 40))
  second_known <- encode_phased_haplotypes(rep(NA, 40), rep(0, 40))

  # A on the first haplotype stays A; the missing second is drawn as either allele
  expect_setequal(unique(first_known), c("AA", "AT"))
  # T on the second haplotype stays T
  expect_setequal(unique(second_known), c("AT", "TT"))
})
