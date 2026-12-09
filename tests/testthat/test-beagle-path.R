# Tests: finding Java and Beagle --------------------------------------------------
#
# Beagle is a .jar run with `java -jar`, identified by the banner it prints when run without
# arguments. A fake java on the PATH prints the contents of the "jar" it is given, so each
# fake jar here is a text file holding the banner it should print.

beagle55_banner <- c("beagle.27Feb25.75f.jar (version 5.5)",
                     "Copyright (C) 2014-2024 Brian L. Browning",
                     "Usage: java -jar beagle.27Feb25.75f.jar [arguments]")
beagle52_banner <- c("beagle.28Jun21.220.jar (version 5.2)", "Usage: java -jar beagle.jar")
not_beagle_banner <- c("Some other program 1.0")

# A search with nothing configured, HOME at a fresh directory, and the PATH holding a fake
# java plus the given directories. Returns the home directory.
local_beagle_search <- function(path_dirs = character(), env = parent.frame()) {
  home <- withr::local_tempdir(.local_envir = env)
  java_dir <- withr::local_tempdir(.local_envir = env)
  fake_java(java_dir)
  withr::local_options(HapSelect.beagle_path = NULL, .local_envir = env)
  withr::local_envvar(HOME = home,
                      PATH = paste(c(java_dir, path_dirs), collapse = .Platform$path.sep),
                      .local_envir = env)
  home
}


# Java ---------------------------------------------------------------------------------

test_that("find_java returns the java on the PATH", {
  skip_on_os("windows")
  java_dir <- withr::local_tempdir()
  java <- fake_java(java_dir)
  withr::local_envvar(PATH = java_dir)

  expect_equal(normalizePath(find_java()), java)
})

test_that("find_java explains that Beagle needs Java when there is none", {
  withr::local_envvar(PATH = withr::local_tempdir())

  expect_error(find_java(), "No Java runtime found on the PATH")
})


# Identifying what was found ------------------------------------------------------

test_that("identify_beagle tells Beagle 5.5 from other Beagles and other jars", {
  skip_on_os("windows")
  local_beagle_search()
  dir <- withr::local_tempdir()

  expect_equal(identify_beagle(fake_jar(dir, "beagle.a.jar", beagle55_banner)),
               list(status = "ok", banner = beagle55_banner[1]))
  expect_equal(identify_beagle(fake_jar(dir, "beagle.b.jar", beagle52_banner)),
               list(status = "wrong_version", banner = beagle52_banner[1]))
  expect_equal(identify_beagle(fake_jar(dir, "beagle.c.jar", not_beagle_banner)),
               list(status = "not_beagle", banner = not_beagle_banner))
  expect_equal(identify_beagle(fake_jar(dir, "beagle.d.jar", character())),
               list(status = "not_beagle", banner = "no output"))
})

test_that("a rejected jar is described by its path, banner and reason", {
  wrong <- describe_beagle_rejection("/x/beagle.jar", list(status = "wrong_version", banner = "b"))
  expect_equal(wrong, "/x/beagle.jar\n    b\n    Beagle version is wrong, HapSelect requires Beagle 5.5")

  other <- describe_beagle_rejection("/x/beagle.jar", list(status = "not_beagle", banner = "b"))
  expect_match(other, "does not look like a Beagle .jar file", fixed = TRUE)
})


# Resolving a given path ----------------------------------------------------------

test_that("a directory with one beagle jar resolves to that jar", {
  dir <- withr::local_tempdir()
  jar <- fake_jar(dir, "beagle.27Feb25.75f.jar", beagle55_banner)

  expect_equal(resolve_beagle_candidate(dir), jar)
})

test_that("a directory with several beagle jars resolves to beagle.jar, not a guess", {
  dir <- withr::local_tempdir()
  fake_jar(dir, "beagle.a.jar", beagle55_banner)
  fake_jar(dir, "beagle.b.jar", beagle55_banner)

  expect_equal(resolve_beagle_candidate(dir), normalizePath(file.path(dir, "beagle.jar"), mustWork = FALSE))
})

test_that("the install location is ~/bin, or nothing when HOME is not set", {
  skip_on_os("windows")
  home <- withr::local_tempdir()

  withr::with_envvar(c(HOME = home), expect_equal(beagle_default_install_dir(), file.path(home, "bin")))
  withr::with_envvar(c(HOME = NA), expect_equal(beagle_default_install_dir(), ""))
})


# Verifying and setting a path ----------------------------------------------------

test_that("verify_beagle_path rejects anything but a single non-empty string", {
  for (bad in list(NULL, 1, c("a", "b"), "")) {
    expect_error(verify_beagle_path(bad, "CONSEQUENCE"), "single non-empty character string.\nCONSEQUENCE",
                 fixed = TRUE)
  }
})

test_that("verify_beagle_path says where it looked when nothing is there", {
  dir <- withr::local_tempdir()

  expect_error(verify_beagle_path(file.path(dir, "beagle.jar"), "CONSEQUENCE"), "No Beagle .jar found at")
})

test_that("verify_beagle_path rejects a jar that is not Beagle 5.5, saying why", {
  skip_on_os("windows")
  local_beagle_search()
  jar <- fake_jar(withr::local_tempdir(), "beagle.jar", beagle52_banner)

  err <- expect_error(verify_beagle_path(jar, "CONSEQUENCE"), "not Beagle 5.5")
  expect_match(conditionMessage(err), beagle52_banner[1], fixed = TRUE)
  expect_match(conditionMessage(err), "CONSEQUENCE$")
})

test_that("set_beagle_path stores a verified jar for the session, and NULL clears it", {
  skip_on_os("windows")
  local_beagle_search()
  dir <- withr::local_tempdir()
  jar <- fake_jar(dir, "beagle.27Feb25.75f.jar", beagle55_banner)

  expect_invisible(set_beagle_path(dir))
  expect_equal(getOption("HapSelect.beagle_path"), jar)

  expect_null(set_beagle_path(NULL))
  expect_null(getOption("HapSelect.beagle_path"))
})

test_that("set_beagle_path leaves the setting alone when given a bad jar", {
  skip_on_os("windows")
  local_beagle_search()
  dir <- withr::local_tempdir()
  good <- fake_jar(file.path(dir, "good"), "beagle.jar", beagle55_banner)
  bad <- fake_jar(file.path(dir, "bad"), "beagle.jar", not_beagle_banner)
  withr::local_options(HapSelect.beagle_path = good)

  expect_error(set_beagle_path(bad), "The Beagle path was not changed")
  expect_equal(getOption("HapSelect.beagle_path"), good)
})


# Searching -------------------------------------------------------------------------

test_that("find_beagle uses the configured jar, and checks it again", {
  skip_on_os("windows")
  local_beagle_search()
  dir <- withr::local_tempdir()
  configured <- fake_jar(dir, "beagle.jar", beagle55_banner)
  withr::local_options(HapSelect.beagle_path = configured)

  expect_equal(find_beagle(), configured)

  # Replaced by another release after it was set
  fake_jar(dir, "beagle.jar", beagle52_banner)
  expect_error(find_beagle(), "This is the Beagle path configured for HapSelect")
})

test_that("find_beagle looks in ~/bin before the PATH", {
  skip_on_os("windows")
  on_path <- fake_jar(withr::local_tempdir(), "beagle.path.jar", beagle55_banner)
  home <- local_beagle_search(dirname(on_path))
  installed <- fake_jar(file.path(home, "bin"), "beagle.home.jar", beagle55_banner)

  expect_equal(find_beagle(), installed)
})

test_that("find_beagle passes over other jars to the first Beagle 5.5", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  old <- fake_jar(file.path(dir, "old"), "beagle.old.jar", beagle52_banner)
  good <- fake_jar(file.path(dir, "good"), "beagle.new.jar", beagle55_banner)
  local_beagle_search(dirname(c(old, good)))

  expect_equal(find_beagle(), good)
})

test_that("find_beagle lists every jar it rejected when none is Beagle 5.5", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  old <- fake_jar(file.path(dir, "old"), "beagle.old.jar", beagle52_banner)
  other <- fake_jar(file.path(dir, "other"), "beagle.other.jar", not_beagle_banner)
  local_beagle_search(dirname(c(old, other, old)))

  err <- expect_error(find_beagle(), "none of them is Beagle 5.5")
  msg <- conditionMessage(err)
  expect_match(msg, beagle52_banner[1], fixed = TRUE)
  expect_match(msg, not_beagle_banner, fixed = TRUE)
  expect_equal(lengths(regmatches(msg, gregexpr(old, msg, fixed = TRUE))), 1L)
})

test_that("find_beagle says where it looked when there is no jar at all", {
  skip_on_os("windows")
  home <- local_beagle_search()

  err <- expect_error(find_beagle(), "Beagle .jar not found")
  expect_match(conditionMessage(err), file.path(home, "bin", "beagle.jar"), fixed = TRUE)
  expect_match(conditionMessage(err), "set_beagle_path", fixed = TRUE)
})


# Running Beagle --------------------------------------------------------------------

test_that("call_beagle runs the found jar with java, held to the core limit", {
  local_mocked_bindings(
    find_java = function() "/usr/bin/java",
    find_beagle = function() "/opt/beagle.jar",
    run_tool_command = function(command, args, on_line = NULL) list(command = command, args = args)
  )
  withr::local_options(HapSelect.cpu_cores = 1)

  run <- call_beagle(c("gt=in.vcf", "out=out"))
  expect_equal(run$command, "/usr/bin/java")
  expect_equal(run$args, c("-jar", "/opt/beagle.jar", "gt=in.vcf", "out=out", "nthreads=1"))
})

test_that("run_beagle_command returns Beagle's output, or stops with it on failure", {
  local_mocked_bindings(call_beagle = function(args, on_line = NULL) list(status = 0L, output = c("a", "b")))
  expect_equal(run_beagle_command("gt=x"), c("a", "b"))

  local_mocked_bindings(call_beagle = function(args, on_line = NULL) list(status = 1L, output = c("bad input")))
  expect_error(run_beagle_command("gt=x"), "Beagle imputation/phasing failed.\nbad input", fixed = TRUE)
})

test_that("an NA path is reported as missing, not as a file that is not there", {
  expect_error(verify_beagle_path(NA_character_, "CONSEQUENCE"),
               "The Beagle path is NA.", fixed = TRUE)
  expect_error(set_beagle_path(NA), "The Beagle path is NA.", fixed = TRUE)
})
