# Run only in a separate process. No RNGkind setter, repository URL dump or worker startup.
out <- Sys.getenv("OUT")
stopifnot(dir.exists(out))
controls <- c(OMP_NUM_THREADS="2", OMP_THREAD_LIMIT="2", KMP_DEVICE_THREAD_LIMIT="2",
  KMP_TEAMS_THREAD_LIMIT="2", BIOCPARALLEL_WORKER_NUMBER="4", OPENBLAS_NUM_THREADS="1",
  R_DATATABLE_NUM_THREADS="1", TESTTHAT_PARALLEL="false", R_BIOC_VERSION="3.25",
  R_KEEP_PKG_SOURCE="yes", "_R_CHECK_FORCE_SUGGESTS_"="true")
allow <- c(names(controls), "LANG", "LC_ALL", "LC_CTYPE", "TZ", "NOT_CRAN", "CI",
  "GITHUB_ACTIONS", "IS_BIOC_BUILD_MACHINE", "_R_CHECK_SUGGESTS_ONLY_",
  "_R_CHECK_LIMIT_CORES_", "_R_CHECK_TIMINGS_", "R_DATATABLE_NUM_PROCS_PERCENT",
  "OPENBLAS_DEFAULT_NUM_THREADS", "GOTO_NUM_THREADS", "BLIS_NUM_THREADS",
  "MKL_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS", "OMP_DYNAMIC", "OMP_PLACES")
settings <- Sys.getenv(allow, unset = NA_character_)
write.csv(data.frame(variable = allow, value = unname(settings)),
          file.path(out, "settings.csv"), row.names = FALSE)
print(sessionInfo())
print(Sys.getlocale())
print(.libPaths())
print(R.version[["svn rev"]])
print(formals(RNGkind))
print(RNGkind())
print(BiocManager::version())
print(packageVersion("BiocVersion"))
print(getOption("mc.cores"))
dt <- data.table::getDTthreads(verbose = TRUE)
cat("data.table effective maximum", dt, "\n")
if (requireNamespace("BiocParallel", quietly = TRUE)) {
  backend <- BiocParallel::bpparam()
  cat("BiocParallel default", class(backend)[1], "workers", BiocParallel::bpworkers(backend), "\n")
} else cat("BiocParallel unavailable in this library\n")
# Probe the exact BLAS path separately from both timed R processes.
writeLines(unname(extSoftVersion()[["BLAS"]]), file.path(out, "blas-path.txt"))
# Apply the package-validation provenance test without archiving remote URLs.
ip <- installed.packages(noCache = TRUE, fields = "RemoteRepos")
bioc <- grepl("bioconductor", ip[, "RemoteRepos"], ignore.case = TRUE)
valid <- grepl("/3\\.25/(bioc|data/annotation|data/experiment|workflows|books)/?$",
               ip[, "RemoteRepos"])
inventory <- data.frame(package = ip[, "Package"], version = ip[, "Version"],
  built = ip[, "Built"], library = match(ip[, "LibPath"], .libPaths()),
  bioc_source = ifelse(bioc, ifelse(valid, "3.25", "unexpected"), ""))
write.csv(inventory, file.path(out, "dependencies.csv"), row.names = FALSE)
stopifnot(identical(Sys.info()[["sysname"]], "Linux"),
          identical(Sys.info()[["machine"]], switch(Sys.getenv("RUNNER_ARCH"),
                    ARM64 = "aarch64", X64 = "x86_64")),
          identical(R.version$arch, Sys.info()[["machine"]]),
          l10n_info()[["UTF-8"]],
          identical(R.version$status, "Under development (unstable)"),
          grepl("^[0-9]+$", R.version[["svn rev"]]),
          "binom.kind" %in% names(formals(RNGkind)),
          identical(as.character(BiocManager::version()), "3.25"),
          startsWith(as.character(packageVersion("BiocVersion")), "3.25."),
          all(settings[names(controls)] == controls), dt == 1L,
          all(valid[bioc]), all(c("BiocVersion", "BiocCheck") %in% ip[bioc, "Package"]),
          all(c("gert","jsonlite","rcmdcheck","testthat") %in% ip[, "Package"]),
          !length(find.package("BreastSubtypeR", lib.loc = .libPaths(), quiet = TRUE)))
# Exercise the native graphics stack outside the test process and the checkout.
print(capabilities(c("png", "cairo")))
stopifnot(all(capabilities(c("png", "cairo"))))
img <- tempfile(fileext = ".png")
grDevices::png(img, type = "cairo")
graphics::plot(1:3)
grDevices::dev.off()
stopifnot(file.size(img) > 0L)
cat("PNG bytes", file.size(img), "\n")
