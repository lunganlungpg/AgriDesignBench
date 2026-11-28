#' Define Experimental Treatments and True Effect Vector
#'
#' @description
#' Creates a validated \code{agri_treatments} object storing treatment labels
#' and true treatment effects \eqn{\tau_1, \dots, \tau_t}. By default, treatment
#' effects are sum-to-zero centered (\eqn{\sum_{k=1}^t \tau_k = 0}) so that
#' the overall intercept \eqn{\mu} remains uniquely identifiable while all
#' pairwise contrasts \eqn{\tau_a - \tau_b} are preserved identically.
#'
#' @param n_treatments Positive integer \eqn{t \ge 2}. Optional if \code{effects}
#'   or \code{labels} is supplied.
#' @param effects Optional numeric vector of true treatment effects. Defaults to
#'   a vector of zeros (global null hypothesis).
#' @param labels Optional character vector of unique treatment labels. Defaults
#'   to \code{"T1", "T2", ...}.
#' @param center Logical; if \code{TRUE} (default), centers \code{effects} to
#'   zero mean.
#'
#' @return An S3 object of class \code{"agri_treatments"}.
#'
#' @examples
#' trt <- define_treatments(n_treatments = 6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
#' print(trt)
#' @export
define_treatments <- function(n_treatments = NULL,
                              effects = NULL,
                              labels = NULL,
                              center = TRUE) {
  if (is.null(n_treatments)) {
    if (!is.null(effects)) {
      n_treatments <- length(effects)
    } else if (!is.null(labels)) {
      n_treatments <- length(labels)
    } else {
      stop("Provide at least one of `n_treatments`, `effects`, or `labels`.", call. = FALSE)
    }
  }
  if (!is.numeric(n_treatments) || length(n_treatments) != 1L || is.na(n_treatments) ||
      n_treatments < 2 || n_treatments != floor(n_treatments)) {
    stop("`n_treatments` must be an integer >= 2.", call. = FALSE)
  }
  t_n <- as.integer(n_treatments)

  if (is.null(effects)) {
    effects <- rep(0, t_n)
  } else {
    if (!is.numeric(effects) || length(effects) != t_n || any(!is.finite(effects))) {
      stop("`effects` must be a finite numeric vector of length `n_treatments`.", call. = FALSE)
    }
    effects <- as.numeric(effects)
  }

  if (is.null(labels)) {
    labels <- paste0("T", seq_len(t_n))
  } else {
    labels <- as.character(labels)
    if (length(labels) != t_n || anyNA(labels) || anyDuplicated(labels) > 0L) {
      stop("`labels` must be a vector of unique non-NA strings of length `n_treatments`.",
           call. = FALSE)
    }
  }

  raw_effects <- effects
  if (isTRUE(center)) {
    effects <- effects - mean(effects)
  }
  names(effects) <- labels
  names(raw_effects) <- labels

  structure(
    list(
      n_treatments = t_n,
      labels = labels,
      effects = effects,
      raw_effects = raw_effects,
      is_null = all(abs(effects - mean(effects)) < 1e-12)
    ),
    class = "agri_treatments"
  )
}

#' @rdname define_treatments
#' @param x An \code{agri_treatments} object.
#' @param ... Additional arguments (unused).
#' @export
print.agri_treatments <- function(x, ...) {
  cat(sprintf("<agri_treatments> t = %d (%s)\n",
              x$n_treatments,
              if (x$is_null) "global null" else "non-null"))
  print(round(x$effects, 4))
  invisible(x)
}

#' Build Treatment Contrast Matrix
#'
#' @description
#' Constructs a validated contrast matrix \eqn{\mathbf{K} \in \mathbb{R}^{q \times t}}
#' satisfying \eqn{\mathbf{K}\mathbf{1}_t = \mathbf{0}_q} for all-pairwise
#' differences, treatment-vs-control comparisons, Helmert contrasts, or a
#' user-supplied matrix.
#'
#' @param treatments Either an \code{agri_treatments} object or a positive
#'   integer \eqn{t \ge 2}.
#' @param type Contrast family: \code{"pairwise"} (default), \code{"control"},
#'   \code{"helmert"}, or \code{"custom"}.
#' @param ref Integer index or label of the reference/control level when
#'   \code{type = "control"}.
#' @param custom_matrix Optional numeric matrix with \eqn{t} columns when
#'   \code{type = "custom"}.
#'
#' @return A numeric matrix \code{K} with \eqn{t} columns and named rows.
#'
#' @examples
#' trt <- define_treatments(4)
#' K <- contrast_matrix(trt, type = "pairwise")
#' rowSums(K)
#' @export
contrast_matrix <- function(treatments,
                            type = c("pairwise", "control", "helmert", "custom"),
                            ref = 1L,
                            custom_matrix = NULL) {
  type <- match.arg(type)
  if (inherits(treatments, "agri_treatments")) {
    t_n <- treatments$n_treatments
    labels <- treatments$labels
  } else if (is.numeric(treatments) && length(treatments) == 1L &&
             treatments >= 2 && treatments == floor(treatments)) {
    t_n <- as.integer(treatments)
    labels <- paste0("T", seq_len(t_n))
  } else {
    stop("`treatments` must be an `agri_treatments` object or an integer >= 2.", call. = FALSE)
  }

  if (type == "pairwise") {
    pairs <- utils::combn(t_n, 2L)
    q <- ncol(pairs)
    K <- matrix(0, nrow = q, ncol = t_n)
    rn <- character(q)
    for (j in seq_len(q)) {
      a <- pairs[1L, j]
      b <- pairs[2L, j]
      K[j, a] <- 1
      K[j, b] <- -1
      rn[j] <- paste0(labels[a], " - ", labels[b])
    }
    rownames(K) <- rn
    colnames(K) <- labels
    return(K)
  }

  if (type == "control") {
    ref_idx <- if (is.character(ref)) match(ref, labels) else as.integer(ref)
    if (is.na(ref_idx) || ref_idx < 1L || ref_idx > t_n) {
      stop("Invalid `ref` treatment index or label.", call. = FALSE)
    }
    others <- setdiff(seq_len(t_n), ref_idx)
    K <- matrix(0, nrow = length(others), ncol = t_n)
    for (j in seq_along(others)) {
      K[j, others[j]] <- 1
      K[j, ref_idx] <- -1
    }
    rownames(K) <- paste0(labels[others], " - ", labels[ref_idx])
    colnames(K) <- labels
    return(K)
  }

  if (type == "helmert") {
    # Orthogonal Helmert contrasts normalized so rows sum to 0
    K <- t(stats::contr.helmert(t_n))
    rownames(K) <- paste0("H", seq_len(t_n - 1L))
    colnames(K) <- labels
    return(K)
  }

  # Custom matrix
  if (is.null(custom_matrix) || !is.matrix(custom_matrix) ||
      ncol(custom_matrix) != t_n || any(!is.finite(custom_matrix))) {
    stop("`custom_matrix` must be a finite numeric matrix with `n_treatments` columns.",
         call. = FALSE)
  }
  if (any(abs(rowSums(custom_matrix)) > 1e-10)) {
    stop("Every row of `custom_matrix` must sum to zero to define valid contrasts.",
         call. = FALSE)
  }
  colnames(custom_matrix) <- labels
  if (is.null(rownames(custom_matrix))) {
    rownames(custom_matrix) <- paste0("C", seq_len(nrow(custom_matrix)))
  }
  custom_matrix
}

#' Validate Treatment Replication Vector
#'
#' @description
#' Checks that an explicit or equal treatment replication vector \eqn{\mathbf{r}}
#' consists of positive integers summing to \code{n_plots}.
#'
#' @param n_treatments Positive integer \eqn{t \ge 2}.
#' @param n_plots Positive integer total active plot count \eqn{N}.
#' @param reps Optional integer vector of length \eqn{t}. When \code{NULL},
#'   requires \code{n_plots} to be an integer multiple of \code{n_treatments}.
#'
#' @return Named integer vector of replications of length \code{n_treatments}.
#'
#' @examples
#' validate_replication(6, 144)
#' @export
validate_replication <- function(n_treatments, n_plots, reps = NULL) {
  if (!is.numeric(n_treatments) || length(n_treatments) != 1L || n_treatments < 2) {
    stop("`n_treatments` must be an integer >= 2.", call. = FALSE)
  }
  if (!is.numeric(n_plots) || length(n_plots) != 1L || n_plots < n_treatments) {
    stop("`n_plots` must be >= `n_treatments`.", call. = FALSE)
  }
  t_n <- as.integer(n_treatments)
  n <- as.integer(n_plots)

  if (is.null(reps)) {
    if (n %% t_n != 0L) {
      stop(sprintf("Equal replication is infeasible: %d plots is not divisible by %d treatments.",
                   n, t_n), call. = FALSE)
    }
    reps_vec <- rep(as.integer(n %/% t_n), t_n)
  } else {
    if (!is.numeric(reps) || length(reps) != t_n || anyNA(reps) ||
        any(reps < 1) || any(reps != floor(reps))) {
      stop("`reps` must be a vector of positive integers of length `n_treatments`.",
           call. = FALSE)
    }
    reps_vec <- as.integer(reps)
    if (sum(reps_vec) != n) {
      stop(sprintf("Sum of `reps` (%d) must equal `n_plots` (%d).", sum(reps_vec), n),
           call. = FALSE)
    }
  }
  reps_vec
}
