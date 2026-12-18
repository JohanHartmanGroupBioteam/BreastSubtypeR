auto233_input <- function() {
    e <- new.env(parent = emptyenv())
    utils::data("OSLO2EMIT0obj", package = "BreastSubtypeR", envir = e)
    e$OSLO2EMIT0obj$data_input
}
auto233_subset <- function(x, i) lapply(x, function(z) z[, i, drop = FALSE])
auto233_run <- function(input, subtype = TRUE, clinical = TRUE, methods = "AUTO") {
    suppressMessages(expect_experimental_ror_pc(BS_Multi(input, methods = methods,
        Subtype = subtype, hasClinical = clinical), n = as.integer(clinical &&
            any(c("ssBC", "ssBC.v2") %in% if (identical(methods, "AUTO"))
                BreastSubtypeR:::get_methods(as.data.frame(SummarizedExperiment::colData(input$se_NC)))$methods
            else methods))))
}

# Each case keeps the real AUTO call and its restoration-disabled control.
auto233_check_orders <- function(long) {
    withr::local_seed(233)
    original <- auto233_input()
    orders <- list(original = seq_len(102), reversed = 102:1,
        permuted = c(seq(2, 102, 2), seq(1, 101, 2)))
    visited <- 0L
    for (order in names(orders)) for (factor_ids in c(FALSE, TRUE))
        for (subtype in c(FALSE, TRUE)) for (clinical in c(FALSE, TRUE)) {
            # Complementary halves retain every pair of flag settings per
            # order. Flip parity on reversal to cover all triples daily.
            odd <- sum(factor_ids, subtype, clinical) %% 2L == 1L
            if (xor(odd, order == "reversed") != long) next
            visited <- visited + 1L
            input <- auto233_subset(original, orders[[order]])
            if (factor_ids) for (n in names(input))
                SummarizedExperiment::colData(input[[n]])$PatientID <-
                    factor(colnames(input[[n]]), levels = c("unused", rev(colnames(input[[n]]))))
            before <- input; seed <- .Random.seed; locale <- Sys.getlocale(); kind <- RNGkind()
            actual <- auto233_run(input, subtype, clinical)
            # Disable only the new post-calculation assembly to compare unchanged
            # BS.all, aggregates, entropy and every unaffected method as objects.
            baseline <- testthat::with_mocked_bindings(auto233_run(input, subtype, clinical),
                .restore_auto_ssbc = function(result, ids, ...) result, .package = "BreastSubtypeR")
            expect_identical(actual[names(actual) != "results"], baseline[names(baseline) != "results"])
            expect_identical(names(actual$results), names(baseline$results))
            for (method in names(actual$results)) {
                if (method %in% c("ssBC", "ssBC.v2")) {
                    expect_auto_ssbc_axes(actual$results[[method]], baseline$results[[method]], colnames(input$se_NC))
                    expect_identical(actual$results[[method]]$BS.all, baseline$results[[method]]$BS.all)
                } else expect_identical(actual$results[[method]], baseline$results[[method]])
            }
            expect_identical(input, before)
            expect_identical(.Random.seed, seed)
            expect_identical(RNGkind(), kind)
            expect_identical(Sys.getlocale(), locale)
        }
    stopifnot(visited == 12L)
}
