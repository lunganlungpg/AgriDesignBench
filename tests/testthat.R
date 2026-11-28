if (requireNamespace("testthat", quietly = TRUE)) {
  library(testthat)
  library(AgriDesignBench)
  test_check("AgriDesignBench")
} else {
  if (!requireNamespace("AgriDesignBench", quietly = TRUE)) {
    # Development fallback when running outside R CMD check before install
    r_files <- sort(list.files("R", pattern = "\\.R$", full.names = TRUE))
    for (f in r_files) source(f, encoding = "UTF-8")
  } else {
    library(AgriDesignBench)
  }

  .adb_stats <- new.env(parent = emptyenv())
  .adb_stats$passed <- 0L
  .adb_stats$failed <- 0L
  .adb_stats$skipped <- 0L
  .adb_stats$failures <- character(0L)
  .adb_stats$current_test <- ""

  record_pass <- function() {
    .adb_stats$passed <- .adb_stats$passed + 1L
    invisible(NULL)
  }
  record_fail <- function(msg) {
    .adb_stats$failed <- .adb_stats$failed + 1L
    full_msg <- sprintf("[%s] %s", .adb_stats$current_test, msg)
    .adb_stats$failures <- c(.adb_stats$failures, full_msg)
    stop(full_msg, call. = FALSE)
  }

  test_that <- function(desc, code) {
    .adb_stats$current_test <- desc
    res <- tryCatch({
      eval.parent(substitute(code))
      TRUE
    }, adb_skip = function(e) {
      .adb_stats$skipped <- .adb_stats$skipped + 1L
      TRUE
    }, error = function(e) {
      message("FAIL: ", conditionMessage(e))
      FALSE
    })
    invisible(res)
  }

  skip <- function(message = "Skipped") {
    cond <- structure(list(message = message), class = c("adb_skip", "condition"))
    signalCondition(cond)
  }

  skip_if_not_installed <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      skip(sprintf("Package '%s' not installed", pkg))
    }
  }

  expect_true <- function(object, info = NULL) {
    if (isTRUE(object)) return(record_pass())
    record_fail(paste("Expected TRUE, got", deparse(object), info))
  }

  expect_false <- function(object, info = NULL) {
    if (identical(object, FALSE)) return(record_pass())
    record_fail(paste("Expected FALSE, got", deparse(object), info))
  }

  expect_equal <- function(object, expected, tolerance = sqrt(.Machine$double.eps)) {
    chk <- all.equal(expected, object, tolerance = tolerance)
    if (isTRUE(chk)) return(record_pass())
    record_fail(paste("Expected equal:", paste(chk, collapse = "; ")))
  }

  expect_identical <- function(object, expected) {
    if (identical(object, expected)) return(record_pass())
    record_fail("Objects are not identical.")
  }

  expect_lt <- function(object, expected) {
    if (isTRUE(all(object < expected))) return(record_pass())
    record_fail(sprintf("Expected %s < %s", deparse(object), deparse(expected)))
  }

  expect_lte <- function(object, expected) {
    if (isTRUE(all(object <= expected))) return(record_pass())
    record_fail(sprintf("Expected %s <= %s", deparse(object), deparse(expected)))
  }

  expect_gt <- function(object, expected) {
    if (isTRUE(all(object > expected))) return(record_pass())
    record_fail(sprintf("Expected %s > %s", deparse(object), deparse(expected)))
  }

  expect_gte <- function(object, expected) {
    if (isTRUE(all(object >= expected))) return(record_pass())
    record_fail(sprintf("Expected %s >= %s", deparse(object), deparse(expected)))
  }

  expect_length <- function(object, n) {
    if (length(object) == n) return(record_pass())
    record_fail(sprintf("Expected length %d, got %d", n, length(object)))
  }

  expect_s3_class <- function(object, class) {
    if (inherits(object, class)) return(record_pass())
    record_fail(sprintf("Expected class '%s', got '%s'", class, paste(class(object), collapse = ",")))
  }

  expect_named <- function(object, expected, ignore.order = FALSE) {
    nm <- names(object)
    ok <- if (ignore.order) setequal(nm, expected) && length(nm) == length(expected) else identical(nm, expected)
    if (ok) return(record_pass())
    record_fail(sprintf("Name mismatch: got [%s]", paste(nm, collapse = ",")))
  }

  expect_match <- function(object, regexp) {
    if (any(grepl(regexp, object))) return(record_pass())
    record_fail(sprintf("Pattern '%s' not matched", regexp))
  }

  expect_error <- function(object, regexp = NULL) {
    err <- tryCatch({
      force(object)
      NULL
    }, error = function(e) e)
    if (is.null(err)) record_fail("Expected an error, but none was thrown.")
    if (!is.null(regexp) && !grepl(regexp, conditionMessage(err))) {
      record_fail(sprintf("Error '%s' did not match '%s'", conditionMessage(err), regexp))
    }
    record_pass()
  }

  expect_warning <- function(object, regexp = NULL) {
    warn_msg <- NULL
    withCallingHandlers(
      force(object),
      warning = function(w) {
        warn_msg <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
    )
    if (is.null(warn_msg)) record_fail("Expected a warning, but none was issued.")
    if (!is.null(regexp) && !grepl(regexp, warn_msg)) {
      record_fail(sprintf("Warning '%s' did not match '%s'", warn_msg, regexp))
    }
    record_pass()
  }

  test_dir <- if (dir.exists("testthat")) "testthat" else file.path("tests", "testthat")
  test_files <- sort(list.files(test_dir, pattern = "^test-.*\\.R$", full.names = TRUE))
  for (tf in test_files) {
    cat(sprintf("Running %s...\n", basename(tf)))
    source(tf, local = new.env(parent = globalenv()), encoding = "UTF-8")
  }

  cat(sprintf("\nSummary: %d passed, %d failed, %d skipped\n",
              .adb_stats$passed, .adb_stats$failed, .adb_stats$skipped))
  if (.adb_stats$failed > 0L) {
    stop(paste(.adb_stats$failures, collapse = "\n"), call. = FALSE)
  }
}
