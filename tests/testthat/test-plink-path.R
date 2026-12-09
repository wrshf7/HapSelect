# Tests: finding PLINK ------------------------------------------------------------
#
# HapSelect runs whatever it finds named plink and reads its version banner, since PuTTY ships
# an unrelated plink and only PLINK 1.9 is supported. Fake executables print the banners here,
# so every outcome can be reached without the real PLINK.

plink19_banner <- "PLINK v1.90b7.2 64-bit (11 Dec 2023)"
plink2_banner <- "PLINK v2.00a5.10LM 64-bit Intel (5 Jan 2024)"
putty_banner <- "plink: Release 0.83"

# A search with nothing configured, HOME at a fresh directory and PATH set to the given
# directories, so only the fakes a test makes can be found
local_plink_search <- function(path_dirs = character(), env = parent.frame()) {
  home <- withr::local_tempdir(.local_envir = env)
  withr::local_options(HapSelect.plink_path = NULL, .local_envir = env)
  withr::local_envvar(HOME = home, PATH = paste(path_dirs, collapse = .Platform$path.sep),
                      .local_envir = env)
  home
}


# Identifying what was found ------------------------------------------------------

test_that("identify_plink tells PLINK 1.9 from other PLINKs and from PuTTY's plink", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()

  ok <- identify_plink(fake_executable(file.path(dir, "a"), "plink", plink19_banner))
  expect_equal(ok, list(status = "ok", banner = plink19_banner))

  v2 <- identify_plink(fake_executable(file.path(dir, "b"), "plink", plink2_banner))
  expect_equal(v2, list(status = "wrong_version", banner = plink2_banner))

  putty <- identify_plink(fake_executable(file.path(dir, "c"), "plink", putty_banner))
  expect_equal(putty, list(status = "not_plink", banner = putty_banner))
})

test_that("identify_plink shows the line naming PLINK, past a decorative header", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  exe <- fake_executable(dir, "plink", c("", "**********", plink19_banner, "more"))

  expect_equal(identify_plink(exe)$banner, plink19_banner)
})

test_that("identify_plink describes an executable that prints nothing as not PLINK", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()

  silent <- identify_plink(fake_executable(dir, "plink"))
  expect_equal(silent, list(status = "not_plink", banner = "no output"))

  # Something that cannot be run at all is treated the same way
  expect_equal(identify_plink(file.path(dir, "missing"))$status, "not_plink")
})

test_that("a rejection names the file, what it printed and what is wrong with it", {
  wrong <- describe_plink_rejection("/x/plink", list(status = "wrong_version", banner = plink2_banner))
  expect_equal(wrong, paste0("/x/plink\n    ", plink2_banner,
                             "\n    PLINK version is wrong, HapSelect requires PLINK 1.9"))

  other <- describe_plink_rejection("/x/plink", list(status = "not_plink", banner = putty_banner))
  expect_match(other, "do you have PuTTY installed?", fixed = TRUE)
})


# Resolving a given path ----------------------------------------------------------

test_that("a directory resolves to the plink inside it, and a file to itself", {
  dir <- withr::local_tempdir()

  expect_equal(resolve_plink_candidate(dir), normalizePath(file.path(dir, plink_exe_name()), mustWork = FALSE))
  expect_equal(resolve_plink_candidate(file.path(dir, "custom-plink")),
               normalizePath(file.path(dir, "custom-plink"), mustWork = FALSE))
})

test_that("a path starting with ~ resolves against the home directory", {
  home <- withr::local_tempdir()
  withr::local_envvar(HOME = home)

  expect_equal(resolve_plink_candidate("~/tools/plink"),
               normalizePath(file.path(home, "tools", "plink"), mustWork = FALSE))
})

test_that("the install location is ~/bin, or nothing when HOME is not set", {
  skip_on_os("windows")
  home <- withr::local_tempdir()

  withr::with_envvar(c(HOME = home), expect_equal(plink_default_install_dir(), file.path(home, "bin")))
  withr::with_envvar(c(HOME = NA), expect_equal(plink_default_install_dir(), ""))
})


# Verifying and setting a path ----------------------------------------------------

test_that("verify_plink_path rejects anything but a single non-empty string", {
  for (bad in list(NULL, 1, c("a", "b"), "")) {
    expect_error(verify_plink_path(bad, "CONSEQUENCE"), "single non-empty character string.\nCONSEQUENCE",
                 fixed = TRUE)
  }
})

test_that("verify_plink_path says where it looked when nothing is there", {
  dir <- withr::local_tempdir()

  expect_error(verify_plink_path(dir, "CONSEQUENCE"),
               paste0("No PLINK executable found at: ", file.path(normalizePath(dir), plink_exe_name())),
               fixed = TRUE)
})

test_that("verify_plink_path rejects a plink that is not PLINK 1.9, saying why", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  exe <- fake_executable(dir, "plink", plink2_banner)

  err <- expect_error(verify_plink_path(exe, "CONSEQUENCE"), "not PLINK 1.9")
  expect_match(conditionMessage(err), plink2_banner, fixed = TRUE)
  expect_match(conditionMessage(err), "PLINK version is wrong", fixed = TRUE)
  expect_match(conditionMessage(err), "CONSEQUENCE$")
})

test_that("verify_plink_path accepts PLINK 1.9, given as the file or its directory", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  exe <- fake_executable(dir, "plink", plink19_banner)

  expect_equal(verify_plink_path(exe, "unused"), exe)
  expect_equal(verify_plink_path(dir, "unused"), exe)
})

test_that("set_plink_path stores a verified path for the session, and NULL clears it", {
  skip_on_os("windows")
  withr::local_options(HapSelect.plink_path = NULL)
  dir <- withr::local_tempdir()
  exe <- fake_executable(dir, "plink", plink19_banner)

  expect_invisible(set_plink_path(dir))
  expect_equal(getOption("HapSelect.plink_path"), exe)

  expect_null(set_plink_path(NULL))
  expect_null(getOption("HapSelect.plink_path"))
})

test_that("set_plink_path leaves the setting alone when given a bad path", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  good <- fake_executable(file.path(dir, "good"), "plink", plink19_banner)
  bad <- fake_executable(file.path(dir, "bad"), "plink", putty_banner)
  withr::local_options(HapSelect.plink_path = good)

  expect_error(set_plink_path(bad), "The PLINK path was not changed")
  expect_equal(getOption("HapSelect.plink_path"), good)
})


# Searching -------------------------------------------------------------------------

test_that("find_plink uses the configured path ahead of any it could find", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  on_path <- fake_executable(file.path(dir, "on_path"), "plink", plink19_banner)
  configured <- fake_executable(file.path(dir, "configured"), "plink", plink19_banner)
  local_plink_search(dirname(on_path))
  withr::local_options(HapSelect.plink_path = configured)

  expect_equal(find_plink(), configured)
})

test_that("find_plink checks the configured path again, in case it changed since", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  configured <- fake_executable(dir, "plink", plink19_banner)
  local_plink_search()
  withr::local_options(HapSelect.plink_path = configured)

  # Replaced by something else after it was set
  fake_executable(dir, "plink", plink2_banner)

  expect_error(find_plink(), "This is the PLINK path configured for HapSelect")
})

test_that("find_plink looks in ~/bin before the PATH", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  on_path <- fake_executable(file.path(dir, "on_path"), "plink", plink19_banner)
  home <- local_plink_search(dirname(on_path))
  installed <- fake_executable(file.path(home, "bin"), "plink", plink19_banner)

  expect_equal(find_plink(), installed)
})

test_that("find_plink passes over other plinks to the first PLINK 1.9 on the PATH", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  putty <- fake_executable(file.path(dir, "putty"), "plink", putty_banner)
  plink2 <- fake_executable(file.path(dir, "plink2"), "plink", plink2_banner)
  plink19 <- fake_executable(file.path(dir, "plink19"), "plink", plink19_banner)
  local_plink_search(dirname(c(putty, plink2, plink19)))

  expect_equal(find_plink(), plink19)
})

test_that("find_plink lists every plink it rejected when none is PLINK 1.9", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  putty <- fake_executable(file.path(dir, "putty"), "plink", putty_banner)
  plink2 <- fake_executable(file.path(dir, "plink2"), "plink", plink2_banner)
  # The same directory twice on the PATH is checked, and listed, once
  local_plink_search(dirname(c(putty, plink2, putty)))

  err <- expect_error(find_plink(), "none of them is PLINK 1.9")
  msg <- conditionMessage(err)
  expect_match(msg, putty_banner, fixed = TRUE)
  expect_match(msg, plink2_banner, fixed = TRUE)
  expect_equal(lengths(regmatches(msg, gregexpr(putty, msg, fixed = TRUE))), 1L)
  expect_match(msg, "set_plink_path", fixed = TRUE)
})

test_that("find_plink says where it looked when there is no plink at all", {
  dir <- withr::local_tempdir()
  home <- local_plink_search(dir)

  err <- expect_error(find_plink(), "PLINK executable not found")
  expect_match(conditionMessage(err), file.path(home, "bin", plink_exe_name()), fixed = TRUE)
  expect_match(conditionMessage(err), "inst/scripts/install/", fixed = TRUE)
})

test_that("an NA path is reported as missing, not as a file that is not there", {
  expect_error(verify_plink_path(NA_character_, "CONSEQUENCE"),
               "The PLINK path is NA.", fixed = TRUE)
  expect_error(set_plink_path(NA), "The PLINK path is NA.", fixed = TRUE)
})
