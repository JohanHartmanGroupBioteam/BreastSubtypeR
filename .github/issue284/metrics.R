# Summarize only after the timed interval. Raw reporter output stays in replay.log.
timing_tables <- function(x, delta, conversion, out, call_wall) {
  stopifnot(is.data.frame(x), nrow(x) > 0L,
    all(c("file", "test", "passed", "failed", "error", "skipped", "warning",
          "user", "system", "real", "result") %in% names(x)))
  warnings <- data.frame(block = integer(), file = character(), test = character(),
                         line = integer(), text = character())
  for (i in which(x$warning > 0)) {
    for (cnd in x$result[[i]]) if (inherits(cnd, "expectation_warning")) {
      warnings <- rbind(warnings, data.frame(block = i, file = x$file[i], test = x$test[i],
        line = if (length(cnd$srcref)) as.integer(cnd$srcref[1]) else NA_integer_,
        text = conditionMessage(cnd)))
    }
  }
  save_table <- function(y, name) write.csv(y, file.path(out, name), row.names = FALSE,
                                             fileEncoding = "UTF-8")
  save_table(warnings, "warnings.csv")
  x$result <- NULL
  x$block <- seq_len(nrow(x))
  x$cpu <- x$user + x$system
  save_table(x, "blocks.csv")
  ids <- sort(enc2utf8(paste(x$file, x$test, sep = "\t")), method = "radix")
  idfile <- file.path(out, "block-ids.txt")
  writeBin(charToRaw(paste(ids, collapse = "\n")), idfile)
  fingerprint <- unname(tools::sha256sum(idfile))
  stopifnot(is.finite(call_wall), call_wall > 0, all(is.finite(as.matrix(x[c("user", "system", "real")]))),
            all(x$real >= 0), sum(x$real) > 0)
  rank_by_wall <- function(y) {
    y <- y[order(-y$real), , drop = FALSE]
    y$share_of_block_wall_pct <- 100 * y$real / sum(x$real)
    y$share_of_replay_call_pct <- 100 * y$real / call_wall
    y$cumulative_block_pct <- cumsum(y$share_of_block_wall_pct)
    y
  }
  save_table(rank_by_wall(x), "ranked-blocks.csv")
  f <- aggregate(cbind(blocks = rep(1L, nrow(x)), real, user, system, cpu,
                       passed, failed, error, skipped, warning) ~ file, x, sum)
  save_table(rank_by_wall(f), "ranked-files.csv")
  s <- data.frame(files = nrow(f), blocks = nrow(x), passed = sum(x$passed),
    failed = sum(x$failed), errors = sum(x$error), skipped_blocks = sum(x$skipped),
    warnings = sum(x$warning), replay_call_wall = call_wall, r_elapsed = delta[[3]],
    replay_call_user = delta[[1]],
    replay_call_system = delta[[2]], child_user = delta[[4]], child_system = delta[[5]],
    block_wall = sum(x$real), block_user = sum(x$user), block_system = sum(x$system),
    outside_blocks = call_wall - sum(x$real),
    outside_blocks_pct = 100 * (call_wall - sum(x$real)) / call_wall,
    conversion_wall = conversion,
    block_ids_sha256 = fingerprint)
  save_table(s, "summary.csv")
  list(summary = s, warnings = warnings)
}

# This is a review alarm for the pinned reference, not a general package policy.
# Keep output even on any count, test-ID, runtime-path or warning drift.
check_reference <- function(tables) {
  s <- tables$summary
  w <- tables$warnings
  wanted <- "Buggy BTPE algorithm used for rbinom()"
  ids <- "620679c30250e620e14cd1bbbb7e62cc35a97f27d29133ef731bc98296994b22"
  itr <- "test-issue199-itr-bounds.R"
  pca <- "test-pcapam50-locale-reference.R"
  issues <- character()
  require_match <- function(ok, label) {
    if (!isTRUE(ok)) issues <<- c(issues, label)
  }
  require_match(s$files == 73L && s$blocks == 465L &&
                identical(s$block_ids_sha256, ids), "block inventory")
  require_match(s$passed == 59616L && s$failed == 0L && s$errors == 0L &&
                s$skipped_blocks == 0L, "replay outcome")
  require_match(s$warnings == 16L && nrow(w) == 16L && all(w$text == wanted) &&
                sum(w$file == itr) == 12L && sum(w$file == pca) == 4L, "replay warnings")
  if (length(issues)) stop("Review reference drift in ", paste(issues, collapse = ", "))
  invisible(TRUE)
}
