# Coverage report for CI
#
# Runs covr over the package, writes a Markdown report to the GitHub step summary (or to
# stdout when run locally), and fails if total coverage is below COVERAGE_FLOOR.
#
# Run from the package root:
#   Rscript .github/scripts/coverage_report.R
#
# Files left out of coverage are listed in .covrignore, which covr reads itself.

cov <- covr::package_coverage(quiet = FALSE)

pct <- function(x) mean(x > 0) * 100

# Lines, each counted once, split into R and C++
lines <- covr::tally_coverage(cov, by = "line")
lines$lang <- ifelse(grepl("\\.(cpp|h)$", lines$filename), "C++", "R")

total_pct <- pct(lines$value)
floor_pct <- as.numeric(Sys.getenv("COVERAGE_FLOOR", "0"))
passed <- total_pct >= floor_pct

summarise <- function(rows) {
  c(pct = pct(rows$value), covered = sum(rows$value > 0), total = nrow(rows))
}

by_lang <- lapply(split(lines, lines$lang), summarise)

by_file <- do.call(rbind, lapply(split(lines, lines$filename), function(rows) {
  s <- summarise(rows)
  data.frame(file = rows$filename[1], pct = s[["pct"]], covered = s[["covered"]],
             total = s[["total"]])
}))
by_file <- by_file[order(by_file$pct, by_file$file), ]


# Environment ------------------------------------------------------------------

# First line a command prints, or a note when it cannot be run
first_line <- function(command, args) {
  if (!nzchar(Sys.which(command))) return("not found")
  out <- tryCatch(
    suppressWarnings(system2(command, args, stdout = TRUE, stderr = TRUE)),
    error = function(e) character()
  )
  out <- trimws(out[nzchar(trimws(out))])
  if (length(out) == 0) "no version output" else out[1]
}

beagle_version <- function() {
  # The install step copies Beagle to ~/bin, where HapSelect looks for it
  jars <- list.files(path.expand("~/bin"), pattern = "^beagle.*\\.jar$", full.names = TRUE,
                     ignore.case = TRUE)
  if (length(jars) == 0) return("not found")
  # With no arguments Beagle prints its usage, headed by "beagle.<date>.jar (version 5.5)"
  first_line("java", c("-jar", shQuote(jars[1])))
}

pkg_version <- function(pkg) {
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) "not installed")
}

commit <- Sys.getenv("GITHUB_SHA", unset = "")
if (!nzchar(commit)) {
  commit <- tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                     error = function(e) "unknown")
}
ref <- Sys.getenv("GITHUB_HEAD_REF", unset = "")
if (!nzchar(ref)) ref <- Sys.getenv("GITHUB_REF_NAME", unset = "local")

environment_rows <- c(
  "HapSelect" = unname(read.dcf("DESCRIPTION", fields = "Version")[1, 1]),
  "Commit" = sprintf("`%s` (%s)", substr(commit[1], 1, 7), ref),
  "R" = R.version.string,
  "Platform" = utils::sessionInfo()$running,
  "covr" = pkg_version("covr"),
  "testthat" = pkg_version("testthat"),
  "PLINK" = first_line("plink", "--version"),
  "Beagle" = beagle_version(),
  "Java" = first_line("java", "-version"),
  "Tools required by tests" = if (nzchar(Sys.getenv("HAPSELECT_REQUIRE_TOOLS"))) "yes" else "no (missing tools skip)"
)


# Exclusions -------------------------------------------------------------------

ignored_files <- if (file.exists(".covrignore")) {
  x <- trimws(readLines(".covrignore", warn = FALSE))
  x[nzchar(x) & !startsWith(x, "#")]
} else {
  character()
}

# Lines between "# nocov start" and "# nocov end", and single lines marked "# nocov", per file
nocov_lines <- function(path) {
  src <- readLines(path, warn = FALSE)
  starts <- grep("#\\s*nocov start", src)
  ends <- grep("#\\s*nocov end", src)
  in_block <- sum(vapply(starts, function(s) {
    e <- ends[ends > s]
    if (length(e) == 0) length(src) - s + 1 else e[1] - s + 1
  }, numeric(1)))
  single <- length(grep("#\\s*nocov\\s*$", src))
  in_block + single
}

sources <- list.files(c("R", "src"), pattern = "\\.(R|cpp|h)$", full.names = TRUE)
sources <- setdiff(sources, ignored_files)
nocov <- vapply(sources, nocov_lines, numeric(1))
nocov <- nocov[nocov > 0]


# Report -----------------------------------------------------------------------

fmt_pct <- function(x) sprintf("%.1f%%", x)

out <- c(
  "## HapSelect Coverage",
  "",
  sprintf("**Total: %s** %s floor of %s %s",
          fmt_pct(total_pct), if (passed) "meets the" else "is below the", fmt_pct(floor_pct),
          if (passed) "✅" else "❌"),
  "",
  "| | Coverage | Lines covered |",
  "| --- | --- | --- |",
  vapply(names(by_lang), function(l) {
    s <- by_lang[[l]]
    sprintf("| %s | %s | %d / %d |", l, fmt_pct(s[["pct"]]), s[["covered"]], s[["total"]])
  }, character(1)),
  "",
  "### Files",
  "",
  "Lowest coverage first.",
  "",
  "| File | Coverage | Lines covered | Lines missed |",
  "| --- | --- | --- | --- |",
  sprintf("| `%s` | %s | %d / %d | %d |", by_file$file, fmt_pct(by_file$pct),
          by_file$covered, by_file$total, by_file$total - by_file$covered),
  "",
  "### Excluded from coverage",
  "",
  "Whole files, from `.covrignore`:",
  "",
  if (length(ignored_files)) paste0("- `", ignored_files, "`") else "- none",
  "",
  "Lines marked `# nocov`:",
  "",
  if (length(nocov)) {
    c("| File | Lines |", "| --- | --- |", sprintf("| `%s` | %d |", names(nocov), nocov))
  } else {
    "- none"
  },
  "",
  "### Environment",
  "",
  "| | |",
  "| --- | --- |",
  sprintf("| %s | %s |", names(environment_rows), gsub("|", "\\|", environment_rows, fixed = TRUE))
)

summary_file <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(summary_file)) writeLines(out, summary_file)
cat(out, sep = "\n")

if (!passed) {
  stop(sprintf("Coverage %.1f%% is below the floor of %.1f%%.", total_pct, floor_pct))
}
