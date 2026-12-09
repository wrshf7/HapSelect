test_that("format_plink_ld converts PLINK output to HapSelect LD format", {
  tmp_dir <- tempfile("plink_ld_test_")
  dir.create(tmp_dir)
  prefix <- file.path(tmp_dir, "toy")
  bim_path <- paste0(prefix, ".bim")
  ld_path <- file.path(tmp_dir, "toy.ld")

  writeLines(
    c(
      "1 snp1 0 100 A G",
      "1 snp2 0 200 A G",
      "1 snp3 0 300 A G",
      "2 snp4 0 100 A G",
      "2 snp5 0 200 A G"
    ),
    bim_path
  )

  writeLines(
    c(
      "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2",
      "1 100 snp1 1 200 snp2 0.81",
      "1 100 snp1 1 300 snp3 0.25",
      "2 100 snp4 2 200 snp5 0.64"
    ),
    ld_path
  )

  bim <- HapSelect:::read_plink_bim(bim_path)
  observed <- format_plink_ld(ld_path, bim_path)

  expected <- data.frame(
    Chrom = c(1, 1, 2),
    Locus1 = c(1, 1, 1),
    Locus2 = c(2, 3, 2),
    Name1 = c("snp1", "snp1", "snp4"),
    Name2 = c("snp2", "snp3", "snp5"),
    LD = c(0.81, 0.25, 0.64),
    stringsAsFactors = FALSE
  )

  expect_equal(bim$Locus, c(1, 2, 3, 1, 2))
  expect_equal(observed, expected)
})


test_that("format_plink_ld keeps marker names that look like numbers exactly", {
  # Read as numbers, 007 would become 7 and 1e5 would become 1e+05, and no longer match
  tmp_dir <- tempfile("plink_ld_names_")
  dir.create(tmp_dir)
  bim_path <- file.path(tmp_dir, "toy.bim")
  ld_path <- file.path(tmp_dir, "toy.ld")

  writeLines(c("1 007 0 100 A G", "1 1e5 0 200 A G", "1 snp3 0 300 A G"), bim_path)
  writeLines(
    c(
      " CHR_A         BP_A SNP_A  CHR_B         BP_B SNP_B           R2 ",
      "     1          100   007      1          200   1e5         0.81 ",
      "     1          200   1e5      1          300  snp3         0.25 "
    ),
    ld_path
  )

  observed <- format_plink_ld(ld_path, bim_path)

  expect_identical(observed$Name1, c("007", "1e5"))
  expect_identical(observed$Name2, c("1e5", "snp3"))
  expect_equal(observed$Locus1, c(1, 2))
  expect_equal(observed$LD, c(0.81, 0.25))
})


test_that("plink_pairwise_ld errors when the PLINK fileset is incomplete", {
  expect_error(
    plink_pairwise_ld("missing_prefix"),
    "Missing required PLINK input files"
  )
})

test_that("plink_pairwise_ld_geno errors when geno is not a valid data frame", {
  expect_error(
    plink_pairwise_ld_geno("not_a_data_frame"),
    "geno must be a data frame"
  )
  expect_error(
    plink_pairwise_ld_geno(data.frame(a = 1, b = 2, c = 3)),
    "geno must be a data frame"
  )
})


# Progress reporting ------------------------------------------------------------
#
# Both entry points report the one plink_ld step, so a call shows one step whichever
# input it starts from, and the genotype path's own preparation falls inside it.

plink_progress_genotypes <- function() {
  data.frame(
    marker = paste0("m", 1:4),
    chrom = rep(1, 4),
    pos = seq(100, 400, by = 100),
    ind1 = c(0, 0, 2, 0),
    ind2 = c(0, 1, 2, 0),
    ind3 = c(1, 1, 1, 0),
    ind4 = c(1, 2, 1, 1),
    ind5 = c(2, 2, 0, 1),
    stringsAsFactors = FALSE
  )
}

# The counted progress events, in order
counted_progress <- function(events) {
  Filter(function(e) identical(e$event, "progress") && !is.null(e$current), events)
}

test_that("plink_pairwise_ld_geno reports a single plink_ld step, moving through each stage", {
  skip_if_no_plink()
  old <- options(HapSelect.progress_interval = 0)
  on.exit(options(old), add = TRUE)

  events <- with_machine_logging(function() plink_pairwise_ld_geno(plink_progress_genotypes()))
  progress <- counted_progress(events)
  currents <- vapply(progress, function(e) e$current, numeric(1))

  expect_equal(kinds(events)[c(1, length(events))], c("step_started", "step_finished"))
  expect_true(all(steps(events) == "plink_ld"))
  expect_equal(events[[length(events)]]$status, "succeeded")

  # Writing the input, converting it, running PLINK and reading its output, 100 steps each
  expect_equal(progress[[length(progress)]]$total, 400)
  expect_equal(currents[length(currents)], 400)
  expect_false(is.unsorted(currents))
  messages <- unlist(lapply(events, function(e) e$message))
  expect_true(all(c("Writing genotypes for PLINK", "Converting to PLINK format",
                    "Reading LD results") %in% messages))
  expect_true(any(grepl("^Calculating LD [0-9]+%$", messages)))
})


test_that("plink_pairwise_ld moves through running PLINK and reading its output", {
  skip_if_no_plink()

  prefix <- tempfile("plink_progress_")
  HapSelect:::write_plink_ped_map(plink_progress_genotypes(), prefix)
  HapSelect:::run_plink_command(c("--file", prefix, "--make-bed", "--out", prefix,
                                  "--chr-set", "1"))

  events <- with_machine_logging(function() {
    plink_pairwise_ld(prefix, extra_args = c("--chr-set", "1"))
  })
  progress <- counted_progress(events)

  expect_true(all(steps(events) == "plink_ld"))
  expect_equal(events[[length(events)]]$status, "succeeded")
  expect_equal(progress[[length(progress)]]$total, 200)
  expect_equal(progress[[length(progress)]]$current, 200)
})


test_that("a failed PLINK run stops with PLINK's output and a failed step", {
  skip_if_no_plink()

  events <- with_machine_logging(function() {
    expect_error(
      plink_pairwise_ld_geno(plink_progress_genotypes(), extra_args = "--not-a-real-flag"),
      "PLINK LD calculation failed[\\s\\S]*not-a-real-flag", perl = TRUE
    )
  })

  expect_equal(events[[length(events)]]$step, "plink_ld")
  expect_equal(events[[length(events)]]$status, "failed")
})


test_that("plink_pairwise_ld_geno reports a rejected input as a failed plink_ld step", {
  events <- with_machine_logging(function() {
    expect_error(plink_pairwise_ld_geno("not_a_data_frame"), "geno must be a data frame")
  })

  expect_equal(kinds(events), c("step_started", "step_finished"))
  expect_equal(steps(events), c("plink_ld", "plink_ld"))
  expect_equal(events[[2]]$status, "failed")
  expect_match(events[[2]]$message, "geno must be a data frame")
})


# Following PLINK's own progress -------------------------------------------------
#
# PLINK redraws a percentage in place for each pass of a command. These feed the parser the
# pieces run_tool_command() hands over for output captured from PLINK 1.9.

# Stages that record where they were moved to, in place of a progressor
recording_stages <- function() {
  seen <- new.env()
  seen$at <- numeric()
  seen$messages <- character()
  list(
    seen = seen,
    within = function(fraction, message = NULL) {
      seen$at <- c(seen$at, fraction)
      seen$messages <- c(seen$messages, message)
    },
    finish = function() NULL
  )
}

# Hand the parser each piece of some output, as run_tool_command() would
feed_plink <- function(output, passes) {
  stages <- recording_stages()
  parse <- HapSelect:::plink_progress_parser(stages, passes = passes)
  pieces <- HapSelect:::complete_pieces(output, "[\r\n\b]+", final = TRUE)$done
  for (piece in pieces[nzchar(pieces)]) parse(piece)
  stages$seen
}

# Captured from --make-bed on a .ped fileset, with most of each pass's percentages left out
plink_make_bed_output <- paste0(
  "Scanning .ped file... 0%\b\b1%\b\b50%\b\b\b100%.ped scan complete (for binary autoconversion).\n",
  "Performing single-pass .bed write (6070 variants, 444 people).\n",
  "0%\b\b50%\b\b\b94%--file: x-temporary.bed + x-temporary.bim + x-temporary.fam written.\n",
  "6070 variants loaded from .bim file.\n",
  "Calculating allele frequencies... 0%\b\b50%\b\b\b done.\n",
  "--make-bed to x.bed + x.bim + x.fam ... 0%\b\b50%\b\b\bdone.\n"
)

test_that("each pass of a PLINK command gets an equal share of its stage", {
  seen <- feed_plink(plink_make_bed_output, passes = 4)

  # A pass starts after a "...", or when the percentage falls back to 0
  expect_equal(seen$at, c(0, 0.01, 0.5, 1, 1, 1.5, 1.94, 2, 2.5, 3, 3.5) / 4)
  # Each pass is named for what it does, rather than in PLINK's words
  expect_equal(unique(sub(" [0-9]+%$", "", seen$messages)),
               c("Reading genotypes", "Converting genotypes", "Calculating allele frequencies",
                 "Writing PLINK files"))
})


test_that("the --r2 pass is followed through its processing and writing redraws", {
  output <- paste0(
    "Calculating allele frequencies... 0%\b\b100%\b\b\b\b done.\n",
    "--r2 to /tmp/x.ld ... 0% [processing]\b\b\b\b\b\b\b\b\b\b\bwriting]   ",
    "\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b 37% [processing]\b\b\b\b\b\b\b\b\b\b\bwriting]   ",
    "\b\b\b\b\b\b\b\b\b\b\b\b\b          \b\b\b\b\b\b\b\b\b\b\b\bdone.\n"
  )
  seen <- feed_plink(output, passes = 2)

  expect_equal(seen$at, c(0, 1, 1, 1.37) / 2)
  expect_equal(seen$messages[3:4], c("Calculating LD 0%", "Calculating LD 37%"))
})


test_that("a pass PLINK names in a way it is not known by still reads as PLINK running", {
  seen <- feed_plink("Pruning variants... 0%\b\b40%\n", passes = 1)
  expect_equal(seen$messages, c("Running PLINK 0%", "Running PLINK 40%"))
})


test_that("output that is not a percentage moves nothing", {
  seen <- feed_plink("PLINK v1.9.0-rc2 64-bit\nLogging to x.log.\nError: no such file\n", passes = 2)
  expect_length(seen$at, 0)
})


test_that("PLINK stages only move forward, and never past their share", {
  ticks <- numeric()
  messages <- character()
  p <- function(amount = 1, message = NULL) {
    ticks <<- c(ticks, amount)
    messages <<- c(messages, message)
  }
  stages <- HapSelect:::plink_stages(p)

  stages$within(0.5, "half")
  stages$within(0.25, "back")  # a step back only updates the message
  stages$within(3)             # more passes than expected stops at the stage's end
  stages$finish()
  stages$within(0.1)
  stages$finish()

  expect_equal(ticks, c(50, 0, 50, 10, 90))
  expect_equal(sum(ticks), 2 * HapSelect:::PLINK_STAGE_STEPS)
  expect_equal(messages, c("half", "back"))
})


test_that("the .ped file is written a chunk of individuals at a time, reporting as it goes", {
  geno <- plink_progress_genotypes()
  wide <- cbind(geno[, 1:3], do.call(cbind, rep(list(geno[, -(1:3)]), 24)))
  names(wide)[-(1:3)] <- paste0("ind", seq_len(ncol(wide) - 3))
  prefix <- tempfile("ped_chunks_")
  on.exit(unlink(paste0(prefix, c(".ped", ".map"))), add = TRUE)

  fractions <- numeric()
  HapSelect:::write_plink_ped_map(wide, prefix, progress = function(f) fractions <<- c(fractions, f))

  ped <- utils::read.table(paste0(prefix, ".ped"), colClasses = "character")
  expect_equal(nrow(ped), 120)
  expect_equal(ped$V2, paste0("I", 1:120))
  # Individual 6 is ind1's dosages again: 0, 0, 2, 0
  expect_equal(unlist(ped[6, 7:14], use.names = FALSE), c("A", "A", "A", "A", "G", "G", "A", "A"))
  expect_gt(length(fractions), 1)
  expect_false(is.unsorted(fractions))
  expect_equal(fractions[length(fractions)], 1)
})


# Reading PLINK's files ---------------------------------------------------------------------

# A .bim and a .ld written to a fresh directory, as PLINK would leave them
plink_files <- function(bim_lines, ld_lines, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  paths <- list(bim = file.path(dir, "toy.bim"), ld = file.path(dir, "toy.ld"))
  if (!is.null(bim_lines)) writeLines(bim_lines, paths$bim)
  if (!is.null(ld_lines)) writeLines(ld_lines, paths$ld)
  paths
}

toy_bim <- c("1 snp1 0 100 A G", "1 snp2 0 200 A G", "2 snp3 0 100 A G", "2 snp4 0 200 A G")
ld_header <- "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2"

test_that("an empty .ld gives an empty LD table with the expected columns", {
  files <- plink_files(toy_bim, NULL)
  file.create(files$ld)

  ld <- format_plink_ld(files$ld, files$bim)

  expect_equal(nrow(ld), 0)
  expect_named(ld, c("Chrom", "Locus1", "Locus2", "Name1", "Name2", "LD"))
  # The chromosome keeps the .bim's type, so the table binds with non-empty ones
  expect_type(ld$Chrom, typeof(read_plink_bim(files$bim)$Chrom))
})

test_that("pairs across chromosomes are dropped with a warning", {
  files <- plink_files(toy_bim, c(ld_header, "1 100 snp1 1 200 snp2 0.8", "1 200 snp2 2 100 snp3 0.3",
                                  "2 100 snp3 2 200 snp4 0.6"))

  expect_warning(ld <- format_plink_ld(files$ld, files$bim), "cross-chromosome marker pairs")

  expect_equal(ld$Name1, c("snp1", "snp3"))
  expect_equal(ld$LD, c(0.8, 0.6))
})

test_that("the LD table comes out sorted by chromosome and locus, whatever PLINK's order", {
  files <- plink_files(toy_bim, c(ld_header, "2 100 snp3 2 200 snp4 0.6", "1 100 snp1 1 200 snp2 0.8"))

  ld <- format_plink_ld(files$ld, files$bim)

  expect_equal(ld$Name1, c("snp1", "snp3"))
  expect_equal(rownames(ld), c("1", "2"))
})

test_that("a .bim already read can be passed in place of its path", {
  files <- plink_files(toy_bim, c(ld_header, "1 100 snp1 1 200 snp2 0.8"))

  expect_equal(format_plink_ld(files$ld, read_plink_bim(files$bim)), format_plink_ld(files$ld, files$bim))
})

test_that("an .ld without the needed columns, or naming markers the .bim lacks, is rejected", {
  files <- plink_files(toy_bim, c("CHR_A SNP_A CHR_B SNP_B", "1 snp1 1 snp2"))
  expect_error(format_plink_ld(files$ld, files$bim), "must contain the columns SNP_A, SNP_B, and R2")

  files <- plink_files(toy_bim, c(ld_header, "1 100 snp1 1 200 snp9 0.8"))
  expect_error(format_plink_ld(files$ld, files$bim), "not found in the .bim file")

  expect_error(format_plink_ld(file.path(tempdir(), "no-such.ld"), files$bim), "did not produce an .ld output file")
})

test_that("a missing, empty or too narrow .bim is rejected", {
  files <- plink_files(NULL, NULL)
  expect_error(read_plink_bim(files$bim), "PLINK .bim file not found")

  file.create(files$bim)
  expect_error(read_plink_bim(files$bim), "PLINK .bim file is empty")

  writeLines(c("1 snp1 0", "1 snp2 0"), files$bim)
  expect_error(read_plink_bim(files$bim), "at least 4 columns")
})

test_that("loci are numbered from 1 within each chromosome, and extra columns are dropped", {
  files <- plink_files(c(toy_bim, "3 snp5 0 50 A G"), NULL)

  bim <- read_plink_bim(files$bim)

  expect_named(bim, c("Chrom", "SNP", "CM", "Position", "Locus"))
  expect_equal(bim$Locus, c(1, 2, 1, 2, 1))
})


# Writing genotypes for PLINK ---------------------------------------------------------------

test_that("dosages are written as allele pairs, and missing calls as 0 0", {
  dir <- withr::local_tempdir()
  prefix <- file.path(dir, "toy")
  geno <- data.frame(SNP = c("m1", "m2"), Chromosome = 1L, Position = c(500000, 1500000),
                     a = c(0, 2), b = c(1, NA))

  write_plink_ped_map(geno, prefix)

  ped <- strsplit(readLines(paste0(prefix, ".ped")), "\t")
  expect_equal(ped[[1]], c("F1", "I1", "0", "0", "0", "-9", "A", "A", "G", "G"))
  expect_equal(ped[[2]], c("F2", "I2", "0", "0", "0", "-9", "A", "G", "0", "0"))
  # Positions in full, not as 5e+05
  expect_equal(readLines(paste0(prefix, ".map")), c("1\tm1\t0\t500000", "1\tm2\t0\t1500000"))
})

test_that("fractional dosages are refused rather than written as heterozygotes", {
  dir <- withr::local_tempdir()
  geno <- data.frame(SNP = "m1", Chromosome = 1L, Position = 100, a = 0.1, b = 1.9)

  expect_error(write_plink_ped_map(geno, file.path(dir, "toy")), "fractional dosages.*prefer_ds = FALSE")
  expect_false(file.exists(file.path(dir, "toy.ped")))
})
