library(testthat)
library(BreastSubtypeR)

results <- as.data.frame(test_check("BreastSubtypeR", stop_on_warning = TRUE))
stopifnot(nrow(results) > 0L, all(results$passed > 0L), !any(results$skipped))
