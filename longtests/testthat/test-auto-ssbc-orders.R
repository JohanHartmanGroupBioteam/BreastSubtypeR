# R CMD check --test-dir=longtests runs from the check directory's
# tests/testthat. The CI entry point runs in the extracted source tree.
root <- if (dir.exists("../../00_pkg_src")) "../../00_pkg_src/BreastSubtypeR" else "../.."
for (helper in c("helper-experimental-ror-pc.R", "helper-auto-ssbc-contract.R",
                 "helper-auto-ssbc-orders.R"))
    source(file.path(root, "tests", "testthat", helper), local = TRUE)

test_that("OSLO AUTO preserves the complementary flag combinations in every order", {
    auto233_check_orders(long = TRUE)
})
