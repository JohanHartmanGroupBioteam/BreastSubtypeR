# Fresh Rscript --vanilla, with cwd set to the extracted tests directory.
# Linux boot clock, 0.01 s resolution. Keep proc.time() CPU alongside it.
boot <- function() {
  f <- file("/proc/uptime", "r", raw = TRUE)
  on.exit(close(f))
  as.numeric(sub(" .*", "", readLines(f, n = 1L)))
}
run <- function() {
  out <- normalizePath(Sys.getenv("OUT"), mustWork = TRUE)
  driver <- normalizePath(commandArgs(trailingOnly = TRUE)[1L], mustWork = TRUE)
  lib <- normalizePath(Sys.getenv("CHECK_LIB"), mustWork = TRUE)
  pkg <- "BreastSubtypeR"
  expected <- normalizePath(file.path(lib, pkg), mustWork = TRUE)
  options(useFancyQuotes = FALSE)
  stopifnot(identical(Sys.info()[["sysname"]], "Linux"),
            identical(R.version$status, "Under development (unstable)"),
            identical(Sys.getenv("TESTTHAT_PARALLEL"), "false"),
            identical(Sys.getenv("R_TESTS"), ""),
            identical(normalizePath(.libPaths()[1]), lib),
            identical(normalizePath(find.package(pkg)), expected),
            !length(find.package(pkg, lib.loc = .libPaths()[-1], quiet = TRUE)),
            file.exists("testthat.R"), dir.exists("testthat"))
  load_start <- boot()
  library(testthat)
  library(BreastSubtypeR)
  load_end <- boot()
  location <- normalizePath(getNamespaceInfo(asNamespace(pkg), "path"))
  print(location)
  print(R.version.string)
  print(Sys.getlocale())
  print(.libPaths())
  stopifnot(identical(location, expected),
            identical(as.character(getNamespaceVersion(pkg)), "1.7.1"),
            startsWith(as.character(packageVersion("BiocVersion")), "3.25."),
            "binom.kind" %in% names(formals(RNGkind)))
  # Keep the normal serial Check reporter, helpers, file order and installed path.
  b0 <- boot()
  p0 <- proc.time()
  raw <- test_check("BreastSubtypeR", stop_on_failure = FALSE)
  p1 <- proc.time()
  b1 <- boot()
  x <- as.data.frame(raw)
  b2 <- boot()
  times <- data.frame(loading = load_end - load_start, call = b1 - b0, conversion = b2 - b1)
  write.csv(times, file.path(out, "replay-phases.csv"), row.names = FALSE)
  stopifnot(all(is.finite(unlist(times))), all(unlist(times) >= 0))
  source(file.path(driver, "metrics.R"), local = TRUE)
  tables <- timing_tables(x, p1 - p0, times$conversion, out, times$call)
  print(tables$summary)
  writeLines(capture.output(sessionInfo()), file.path(out, "session-after.txt"))
  namespaces <- sort(loadedNamespaces())
  versions <- vapply(namespaces, function(n) as.character(getNamespaceVersion(n)), "")
  write.csv(data.frame(package = namespaces, version = versions),
            file.path(out, "active-packages.csv"), row.names = FALSE)
  if (identical(commandArgs(trailingOnly = TRUE)[2L], "candidate")) {
    # The driver also verifies the digest of all ordered per-test outcomes.
    s <- tables$summary
    stopifnot(s$files == 73L, s$blocks == 465L, s$passed == 58388L,
              s$failed == 0L, s$errors == 0L, s$skipped_blocks == 0L, s$warnings == 16L)
  } else check_reference(tables)
}
run()
