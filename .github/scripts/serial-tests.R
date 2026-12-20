# Exercise cross-file interactions against the installation from R CMD check.
args <- commandArgs(trailingOnly = TRUE)
check <- normalizePath(args[1L], mustWork = TRUE)
.libPaths(c(check, .libPaths()))
Sys.setenv(TESTTHAT_PARALLEL = "false")
library(testthat)
library(BreastSubtypeR)
stopifnot(identical(normalizePath(getNamespaceInfo(asNamespace("BreastSubtypeR"), "path")),
                    normalizePath(file.path(check, "BreastSubtypeR"), mustWork = TRUE)))
setwd(file.path(check, "00_pkg_src", "BreastSubtypeR", "tests"))
blocks <- as.data.frame(test_check("BreastSubtypeR"))
stopifnot(nrow(blocks) > 0L, !any(blocks$failed > 0L | blocks$error | blocks$skipped))
blocks$result <- NULL
write.csv(blocks, args[2L], row.names = FALSE, fileEncoding = "UTF-8")
