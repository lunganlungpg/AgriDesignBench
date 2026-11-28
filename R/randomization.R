# Internal helper to isolate RNG seed changes without polluting global state
with_reproducible_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(eval.parent(substitute(expr)))
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  if (length(seed) == 1L) {
    set.seed(as.integer(seed))
  } else {
    # Support full 6-integer L'Ecuyer-CMRG stream vectors directly
    assign(".Random.seed", as.integer(seed), envir = .GlobalEnv)
  }
  eval.parent(substitute(expr))
}

#' Generate a Uniform Random Permutation
#'
#' @description
#' Generates a uniform random permutation of \code{1:n} using R's RNG with
#' optional isolated seeding.
#'
#' @param n Positive integer length of permutation.
#' @param seed Optional integer seed (or L'Ecuyer-CMRG state vector). Global RNG
#'   state is restored on exit when provided.
#'
#' @return Integer vector permuting \code{1:n}.
#'
#' @examples
#' randomize_permutation(6, seed = 101)
#' @export
randomize_permutation <- function(n, seed = NULL) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("`n` must be a positive integer.", call. = FALSE)
  }
  n <- as.integer(n)
  with_reproducible_seed(seed, sample.int(n))
}

#' Sample a Uniformly Distributed Latin Square via Jacobson-Matthews MCMC
#'
#' @description
#' Generates an order-\eqn{t} Latin square uniformly across all isotopy classes
#' using the ergodic 3D incidence-cube Markov chain of Jacobson & Matthews (1996),
#' followed by independent random permutations of rows, columns, and symbols.
#'
#' @details
#' Permuting rows, columns, and treatment symbols of a single fixed Latin square
#' samples only one isotopy class (e.g., 1 of 2 classes for \eqn{t=4}, or 1 of 22
#' classes for \eqn{t=6}). The Jacobson-Matthews chain traverses both proper and
#' single-\eqn{(-1)} improper \eqn{t \times t \times t} incidence cubes via
#' \eqn{2 \times 2 \times 2} moves, guaranteeing uniform stationary probability
#' over the entire space of \eqn{t \times t} Latin squares.
#'
#' @param t Integer order \eqn{t \ge 2}.
#' @param burn_in Minimum number of Markov chain steps before accepting a proper
#'   Latin square. Defaults to \code{max(200L, 20L * t^3)}.
#' @param seed Optional integer seed or L'Ecuyer-CMRG state vector.
#'
#' @return An integer \code{t x t} matrix with entries in \code{1:t}, where
#'   every row and every column is a permutation of \code{1:t}.
#'
#' @references
#' Jacobson, M. T., & Matthews, P. (1996). Generating uniformly distributed random
#' Latin squares. \emph{Journal of Combinatorial Designs}, 4(6), 405-437.
#'
#' @examples
#' L <- jacobson_matthews_ls(4, seed = 123)
#' L
#' @export
jacobson_matthews_ls <- function(t, burn_in = NULL, seed = NULL) {
  if (!is.numeric(t) || length(t) != 1L || is.na(t) || t < 2 || t != floor(t)) {
    stop("Latin square order `t` must be an integer >= 2.", call. = FALSE)
  }
  t <- as.integer(t)
  if (is.null(burn_in)) {
    burn_in <- as.integer(max(120L, 5L * t^3))
  } else {
    if (!is.numeric(burn_in) || length(burn_in) != 1L || burn_in < 0) {
      stop("`burn_in` must be a non-negative integer.", call. = FALSE)
    }
    burn_in <- as.integer(burn_in)
  }

  sample_ls <- function() {
    # O(1)-per-step 3-projection representation (xy, xz, yz) of incidence cube
    xy <- matrix(0L, nrow = t, ncol = t)
    xz <- matrix(0L, nrow = t, ncol = t)
    yz <- matrix(0L, nrow = t, ncol = t)
    for (r in seq_len(t)) {
      for (c_i in seq_len(t)) {
        s <- ((r + c_i - 2L) %% t) + 1L
        xy[r, c_i] <- s
        xz[r, s] <- c_i
        yz[c_i, s] <- r
      }
    }

    improper <- FALSE
    neg <- integer(3L)
    alt_r <- integer(2L)
    alt_c <- integer(2L)
    alt_s <- integer(2L)

    # IMPORTANT: Never stop immediately upon first exiting an improper state.
    # Doing so introduces severe stopping-time bias against squares with many
    # intercalates (which have lower entry/exit flow to improper states).
    # Instead, accept only at fixed Markov block boundaries when proper.
    mix_blk <- as.integer(max(60L, 2L * t^3))
    target_step <- burn_in
    step <- 0L
    batch_sz <- max(256L, burn_in + mix_blk)

    refill <- function(sz) {
      list(
        r = sample.int(t, sz, replace = TRUE),
        c = sample.int(t, sz, replace = TRUE),
        s_off = sample.int(t - 1L, sz, replace = TRUE),
        b1 = sample.int(2L, sz, replace = TRUE),
        b2 = sample.int(2L, sz, replace = TRUE),
        b3 = sample.int(2L, sz, replace = TRUE)
      )
    }
    buf <- refill(batch_sz)
    b_idx <- 0L

    while (step < target_step || improper) {
      if (step >= target_step && improper) {
        target_step <- step + mix_blk
      }
      step <- step + 1L
      b_idx <- b_idx + 1L
      if (b_idx > batch_sz) {
        buf <- refill(batch_sz)
        b_idx <- 1L
      }

      if (!improper) {
        r <- buf$r[b_idx]
        c_i <- buf$c[b_idx]
        s_old <- xy[r, c_i]
        idx_p <- buf$s_off[b_idx]
        s <- if (idx_p >= s_old) idx_p + 1L else idx_p

        r_p <- yz[c_i, s]
        c_p <- xz[r, s]
        if (xy[r_p, c_p] == s_old) {
          xy[r, c_i] <- s
          xy[r_p, c_p] <- s
          xy[r, c_p] <- s_old
          xy[r_p, c_i] <- s_old
          xz[r, s] <- c_i
          xz[r_p, s] <- c_p
          xz[r, s_old] <- c_p
          xz[r_p, s_old] <- c_i
          yz[c_i, s] <- r
          yz[c_p, s] <- r_p
          yz[c_p, s_old] <- r
          yz[c_i, s_old] <- r_p
        } else {
          alt_s <- c(xy[r_p, c_p], s)
          alt_c <- c(xz[r_p, s_old], c_i)
          alt_r <- c(yz[c_p, s_old], r)
          xy[r, c_i] <- s
          xy[r, c_p] <- s_old
          xy[r_p, c_i] <- s_old
          xz[r, s] <- c_i
          xz[r, s_old] <- c_p
          xz[r_p, s] <- c_p
          yz[c_i, s] <- r
          yz[c_p, s_old] <- r
          yz[c_p, s] <- r_p
          yz[c_i, s_old] <- r_p
          neg <- c(r_p, c_p, s_old)
          improper <- TRUE
        }
      } else {
        r0 <- neg[1L]
        c0 <- neg[2L]
        s0 <- neg[3L]
        ir <- buf$b1[b_idx]
        ic <- buf$b2[b_idx]
        is <- buf$b3[b_idx]
        r1 <- alt_r[ir]
        rk <- alt_r[3L - ir]
        c1 <- alt_c[ic]
        ck <- alt_c[3L - ic]
        s1 <- alt_s[is]
        sk <- alt_s[3L - is]

        xy[r0, c0] <- sk
        xz[r0, s0] <- ck
        yz[c0, s0] <- rk
        xy[r0, c1] <- s1
        xy[r1, c0] <- s1
        xz[r0, s1] <- c1
        xz[r1, s0] <- c1
        yz[c0, s1] <- r1
        yz[c1, s0] <- r1

        if (xy[r1, c1] == s1) {
          xy[r1, c1] <- s0
          xz[r1, s1] <- c0
          yz[c1, s1] <- r0
          improper <- FALSE
        } else {
          alt_s <- c(xy[r1, c1], s0)
          alt_c <- c(xz[r1, s1], c0)
          alt_r <- c(yz[c1, s1], r0)
          neg <- c(r1, c1, s1)
        }
      }
    }

    # Explicit independent row, column, and symbol permutations
    row_perm <- sample.int(t)
    col_perm <- sample.int(t)
    sym_perm <- sample.int(t)
    matrix(sym_perm[xy[row_perm, col_perm]], nrow = t, ncol = t)
  }

  with_reproducible_seed(seed, sample_ls())
}

#' Compute Reduced Fixed-Effects Treatment Information Matrix
#'
#' @description
#' Computes the symmetric positive semi-definite treatment information matrix
#' \deqn{C_{\mathrm{trt}} = X_\tau^T \left(I_N - X_0 (X_0^T X_0)^- X_0^T\right) X_\tau}
#' numerically via a QR decomposition of the nuisance/blocking matrix \eqn{X_0}.
#'
#' @param X_trt Numeric \eqn{N \times t} treatment incidence matrix.
#' @param X_nuis Optional numeric \eqn{N \times p_0} nuisance/blocking design
#'   matrix (defaults to intercept column \eqn{\mathbf{1}_N}).
#' @param V_inv Optional \eqn{N \times N} positive definite precision matrix
#'   (identity matrix by default for OLS efficiency).
#'
#' @return A symmetric \eqn{t \times t} numeric matrix \eqn{C_{\mathrm{trt}}}.
#'
#' @examples
#' X_t <- model.matrix(~ factor(rep(1:3, each = 4)) - 1)
#' X_0 <- model.matrix(~ factor(rep(1:4, times = 3)))
#' compute_reduced_info_matrix(X_t, X_0)
#' @export
compute_reduced_info_matrix <- function(X_trt, X_nuis = NULL, V_inv = NULL) {
  X_trt <- as.matrix(X_trt)
  n <- nrow(X_trt)
  if (is.null(X_nuis)) {
    X_nuis <- matrix(1, nrow = n, ncol = 1L)
  } else {
    X_nuis <- as.matrix(X_nuis)
  }

  if (is.null(V_inv)) {
    qr_0 <- qr(X_nuis)
    rk <- qr_0$rank
    if (rk == 0L) {
      C_mat <- crossprod(X_trt)
    } else {
      Q0 <- qr.Q(qr_0)[, seq_len(rk), drop = FALSE]
      QtX <- crossprod(Q0, X_trt)
      C_mat <- crossprod(X_trt) - crossprod(QtX)
    }
  } else {
    # GLS whitening via Cholesky of V_inv (or symmetric square root via eigen)
    R_chol <- chol(V_inv)
    W_trt <- R_chol %*% X_trt
    W_nuis <- R_chol %*% X_nuis
    qr_0 <- qr(W_nuis)
    rk <- qr_0$rank
    if (rk == 0L) {
      C_mat <- crossprod(W_trt)
    } else {
      Q0 <- qr.Q(qr_0)[, seq_len(rk), drop = FALSE]
      QtX <- crossprod(Q0, W_trt)
      C_mat <- crossprod(W_trt) - crossprod(QtX)
    }
  }

  0.5 * (C_mat + t(C_mat))
}

#' Check Design Connectedness and Contrast Estimability
#'
#' @description
#' Determines whether all pairwise treatment contrasts are estimable by verifying
#' that the rank of the reduced treatment information matrix \eqn{C_{\mathrm{trt}}}
#' equals \eqn{t - 1} (equivalently, \eqn{\lambda_2(C_{\mathrm{trt}}) > \text{tol}}).
#'
#' @param C_trt Symmetric \eqn{t \times t} treatment information matrix (or an
#'   \code{agri_design} object).
#' @param tol Positive numerical rank tolerance (default \code{1e-8}).
#'
#' @return A list containing \code{is_connected} (logical), \code{rank} (integer),
#'   \code{n_treatments} (integer), \code{lambda_2} (algebraic connectivity),
#'   and \code{eigenvalues} (ascending numeric vector).
#'
#' @examples
#' C_mat <- 4 * (diag(3) - matrix(1/3, 3, 3))
#' check_design_connectedness(C_mat)
#' @export
check_design_connectedness <- function(C_trt, tol = 1e-8) {
  if (inherits(C_trt, "agri_design")) {
    C_trt <- C_trt$efficiency$C_trt
  }
  C_sym <- 0.5 * (as.matrix(C_trt) + t(as.matrix(C_trt)))
  t_n <- nrow(C_sym)
  ev <- sort(eigen(C_sym, symmetric = TRUE, only.values = TRUE)$values)
  rk <- sum(ev > tol * max(1, max(ev)))
  list(
    is_connected = (rk == (t_n - 1L)),
    rank = as.integer(rk),
    n_treatments = as.integer(t_n),
    lambda_2 = if (t_n >= 2L) ev[2L] else 0,
    eigenvalues = ev
  )
}

#' Compute Canonical A- and D-Efficiency Factors
#'
#' @description
#' Evaluates canonical A-efficiency and D-efficiency of a connected experimental
#' design relative to an orthogonal equireplicated design with identical
#' treatment replication vector \eqn{\mathbf{r}}.
#'
#' @details
#' For equireplicated designs with common replication \eqn{r}, non-zero
#' eigenvalues \eqn{\lambda_2 \le \dots \le \lambda_t} of \eqn{C_{\mathrm{trt}}}
#' satisfy:
#' \deqn{E_A = \frac{t - 1}{r \sum_{k=2}^t \lambda_k^{-1}}, \qquad
#'       E_D = \frac{1}{r} \left(\prod_{k=2}^t \lambda_k\right)^{1/(t-1)}.}
#' For unequally replicated designs, efficiency is normalized against the
#' unblocked CRD information matrix \eqn{C_{\mathrm{CRD}} = \text{diag}(\mathbf{r}) -
#' \mathbf{r}\mathbf{r}^T / N} with identical replication vector \eqn{\mathbf{r}}.
#'
#' @param C_trt Symmetric \eqn{t \times t} reduced treatment information matrix.
#' @param reps Positive integer replication vector of length \eqn{t}.
#' @param tol Numerical tolerance for zero eigenvalue detection.
#'
#' @return A list containing \code{A_efficiency}, \code{D_efficiency},
#'   \code{mean_pairwise_var_factor}, \code{is_connected}, \code{C_trt}, and
#'   \code{eigenvalues}.
#'
#' @examples
#' C_bibd <- (7 / 3) * (diag(7) - matrix(1/7, 7, 7))
#' design_efficiency(C_bibd, reps = rep(3, 7))
#' @export
design_efficiency <- function(C_trt, reps, tol = 1e-8) {
  conn <- check_design_connectedness(C_trt, tol = tol)
  t_n <- length(reps)
  if (!conn$is_connected) {
    return(list(
      A_efficiency = 0,
      D_efficiency = 0,
      mean_pairwise_var_factor = Inf,
      is_connected = FALSE,
      C_trt = C_trt,
      eigenvalues = conn$eigenvalues
    ))
  }

  # Canonical non-zero eigenvalues (indices 2..t)
  lam <- conn$eigenvalues[-1L]
  # Average pairwise contrast variance factor = 2/(t-1) * sum(1/lam)
  avg_pair_var <- (2 / (t_n - 1)) * sum(1 / lam)

  # Orthogonal / unblocked baseline with identical replication vector reps
  n_tot <- sum(reps)
  C_base <- diag(reps, nrow = t_n, ncol = t_n) - tcrossprod(reps) / n_tot
  lam_base <- sort(eigen(C_base, symmetric = TRUE, only.values = TRUE)$values)[-1L]
  avg_pair_base <- (2 / (t_n - 1)) * sum(1 / lam_base)

  e_a <- avg_pair_base / avg_pair_var
  e_d <- exp(mean(log(lam)) - mean(log(lam_base)))

  list(
    A_efficiency = as.numeric(e_a),
    D_efficiency = as.numeric(e_d),
    mean_pairwise_var_factor = as.numeric(avg_pair_var),
    is_connected = TRUE,
    C_trt = C_trt,
    eigenvalues = conn$eigenvalues
  )
}

# Internal S3 constructor for agri_design objects
new_agri_design <- function(design_type,
                            field,
                            treatments,
                            layout,
                            replication,
                            efficiency,
                            metadata = list()) {
  structure(
    list(
      design_type = design_type,
      field = field,
      treatments = treatments,
      layout = layout,
      replication = as.integer(replication),
      connected = isTRUE(efficiency$is_connected),
      efficiency = efficiency,
      metadata = metadata
    ),
    class = "agri_design"
  )
}

#' @rdname design_crd
#' @param x An \code{agri_design} object.
#' @param ... Additional arguments (unused).
#' @export
print.agri_design <- function(x, ...) {
  cat(sprintf("<agri_design: %s> t = %d treatments, N = %d plots (%dx%d field)\n",
              x$design_type, x$treatments$n_treatments, x$field$n_plots,
              x$field$nrows, x$field$ncols))
  cat(sprintf("  Replication: [%s] | Connected: %s | A-eff: %.4f | D-eff: %.4f\n",
              paste(x$replication, collapse = ","),
              if (x$connected) "TRUE" else "FALSE",
              x$efficiency$A_efficiency,
              x$efficiency$D_efficiency))
  invisible(x)
}

#' @rdname design_crd
#' @param object An \code{agri_design} object.
#' @export
summary.agri_design <- function(object, ...) {
  out <- list(
    design_type = object$design_type,
    n_treatments = object$treatments$n_treatments,
    n_plots = object$field$n_plots,
    dimensions = c(nrows = object$field$nrows, ncols = object$field$ncols),
    replication = stats::setNames(object$replication, object$treatments$labels),
    connected = object$connected,
    A_efficiency = object$efficiency$A_efficiency,
    D_efficiency = object$efficiency$D_efficiency,
    metadata = object$metadata
  )
  class(out) <- "summary.agri_design"
  out
}
