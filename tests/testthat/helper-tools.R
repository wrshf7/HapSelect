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
