# Helpers for tests that run the external tools HapSelect drives (PLINK, Beagle)
#
# Locally a missing tool skips its tests. CI installs the tools and sets
# HAPSELECT_REQUIRE_TOOLS, so there a missing tool fails instead: otherwise a broken install
# would quietly skip every test that runs a real tool, and the run would still pass.

# Skip, or fail when tools are required, unless finder() locates the tool
skip_if_no_tool <- function(name, finder) {
  found <- !inherits(tryCatch(finder(), error = function(e) e), "error")
  if (found) return(invisible(TRUE))

  if (nzchar(Sys.getenv("HAPSELECT_REQUIRE_TOOLS"))) {
    stop(name, " was not found, and HAPSELECT_REQUIRE_TOOLS is set, so tests that run it ",
         "must not be skipped. Check the tool install step.", call. = FALSE)
  }
  skip(paste(name, "not found"))
}

skip_if_no_plink <- function() skip_if_no_tool("PLINK", HapSelect:::find_plink)

skip_if_no_beagle <- function() skip_if_no_tool("Beagle", HapSelect:::find_beagle)


# Fake executables ---------------------------------------------------------------
#
# Finding PLINK and Beagle means running whatever executable is found and reading what it
# prints. A shell script standing in for the tool lets those tests control what it prints,
# without the real tool. Shell scripts do not run on Windows, so tests using these skip there.

# Write an executable script to dir/name that prints lines, then exits with status
fake_executable <- function(dir, name, lines = character(), status = 0L) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, name)
  body <- if (length(lines)) sprintf("printf '%%s\\n' %s", paste(shQuote(lines), collapse = " ")) else ":"
  writeLines(c("#!/bin/sh", body, sprintf("exit %d", status)), path)
  Sys.chmod(path, "755")
  normalizePath(path)
}

# A java stand-in that prints the contents of the jar it is asked to run, so a "jar" is a text
# file holding the banner it should print. cat is called by its full path because the tests
# that use this narrow the PATH down to their own fakes.
fake_java <- function(dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, "java")
  writeLines(c("#!/bin/sh", "# java -jar <jar> ...", "exec /bin/cat \"$2\""), path)
  Sys.chmod(path, "755")
  normalizePath(path)
}

# Write a fake Beagle jar to dir/name, which fake_java() prints as its banner
fake_jar <- function(dir, name, lines) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, name)
  writeLines(lines, path)
  normalizePath(path)
}
