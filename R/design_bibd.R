# Check Bruck-Ryser-Chowla necessary condition for symmetric BIBD (v = b, r = k)
check_brc_condition <- function(v, k, lambda) {
  n_ord <- k - lambda
  if (v %% 2L == 0L) {
    sq <- round(sqrt(n_ord))
    return(sq * sq == n_ord)
  }
  # Odd v: z^2 = n_ord * x^2 + (-1)^((v-1)/2) * lambda * y^2 must have a non-trivial integer solution.
  # Standard squarefree Hilbert-symbol test over odd primes dividing squarefree parts:
  squarefree <- function(m) {
    m <- as.integer(m)
    if (m <= 1L) return(m)
    res <- 1L
    p <- 2L
    while (p * p <= m) {
      cnt <- 0L
      while (m %% p == 0L) {
        m <- m %/% p
        cnt <- cnt + 1L
      }
      if (cnt %% 2L == 1L) res <- res * p
      p <- p + 1L
    }
    res * m
  }
  odd_prime_factors <- function(m) {
    m <- abs(as.integer(m))
    pf <- integer(0L)
    if (m <= 1L) return(pf)
    while (m %% 2L == 0L) m <- m %/% 2L
    p <- 3L
    while (p * p <= m) {
      if (m %% p == 0L) {
        pf <- c(pf, p)
        while (m %% p == 0L) m <- m %/% p
      }
      p <- p + 2L
    }
    if (m > 1L) pf <- c(pf, m)
    pf
  }
  legendre <- function(a, p) {
    a <- ((a %% p) + p) %% p
    if (a == 0L) return(0L)
    # Euler's criterion via modular exponentiation
    res <- 1L
    base <- a
    e <- (p - 1L) %/% 2L
    while (e > 0L) {
      if (e %% 2L == 1L) res <- (res * base) %% p
      base <- (base * base) %% p
      e <- e %/% 2L
    }
    if (res == p - 1L) -1L else as.integer(res)
  }

  a <- squarefree(n_ord)
  sgn <- if (((v - 1L) %/% 2L) %% 2L == 0L) 1L else -1L
  b_coef <- sgn * squarefree(lambda)

  # Check odd primes dividing a or |b_coef| (must be quadratic residues)
  for (p in odd_prime_factors(a)) {
    if (legendre(b_coef, p) == -1L) return(FALSE)
  }
  for (p in odd_prime_factors(b_coef)) {
    if (legendre(a, p) == -1L) return(FALSE)
  }
  TRUE
}

# Exact incidence solver using unreduced, complement, cyclic difference sets,
# and zero-discrepancy combinatorial search
solve_bibd_incidence <- function(v, b, r, k, lambda) {
  # 1. Exact unreduced or integer multiple of unreduced C(v, k)
  unred_b <- choose(v, k)
  if (abs(b - round(b / unred_b) * unred_b) < 1e-9 && b >= unred_b) {
    mult <- as.integer(round(b / unred_b))
    combs <- utils::combn(v, k)
    N_inc <- matrix(0L, nrow = v, ncol = ncol(combs))
    for (j in seq_len(ncol(combs))) N_inc[combs[, j], j] <- 1L
    if (mult > 1L) {
      N_inc <- do.call(cbind, replicate(mult, N_inc, simplify = FALSE))
    }
    return(N_inc)
  }

  # 2. Complement reduction if k > v/2
  if (k > v / 2) {
    k_c <- v - k
    r_c <- b - r
    lam_c <- b - 2L * r + lambda
    N_comp <- solve_bibd_incidence(v, b, r_c, k_c, lam_c)
    if (is.null(N_comp)) return(NULL)
    return(1L - N_comp)
  }

  # 3. Known exact classic families & quadratic residue symmetric designs
  # Paley symmetric BIBD: v = b prime == 3 (mod 4), k = (v-1)/2, lambda = (v-3)/4
  is_prime <- function(n) {
    if (n < 2L) return(FALSE)
    if (n %in% c(2L, 3L, 5L, 7L)) return(TRUE)
    if (n %% 2L == 0L || n < 9L) return(FALSE)
    all(n %% seq(3L, floor(sqrt(n)), by = 2L) != 0L)
  }
  if (v == b && is_prime(v) && (v %% 4L == 3L) &&
      k == (v - 1L) %/% 2L && lambda == (v - 3L) %/% 4L) {
    qres <- unique((seq_len(v - 1L)^2) %% v)
    N_inc <- matrix(0L, nrow = v, ncol = v)
    for (j in seq_len(v)) {
      pts <- ((qres + j - 1L) %% v) + 1L
      N_inc[pts, j] <- 1L
    }
    return(N_inc)
  }

  # 4. Cyclic difference family search when v | b (exact b = m * v base blocks)
  if (b %% v == 0L) {
    m_base <- b %/% v
    for (trial in seq_len(2000L)) {
      N_inc <- matrix(0L, nrow = v, ncol = b)
      for (m_i in seq_len(m_base)) {
        base <- sample.int(v, k) - 1L
        for (s in seq_len(v)) {
          pts <- ((base + s - 1L) %% v) + 1L
          N_inc[pts, (m_i - 1L) * v + s] <- 1L
        }
      }
      conc <- tcrossprod(N_inc)
      diag(conc) <- 0L
      if (all(conc[upper.tri(conc)] == lambda)) return(N_inc)
    }
  }

  # 5. Exact combinatorial interchange / SA solver minimizing concurrence MSE to 0
  # Initialize incidence matrix with exact row sums r and col sums k
  N_inc <- matrix(0L, nrow = v, ncol = b)
  # Greedy regular bipartite initialization via Gale-Ryser / residual col capacities
  col_cap <- rep(k, b)
  ok_init <- TRUE
  for (i in seq_len(v)) {
    ord_c <- order(col_cap, decreasing = TRUE)
    chosen <- ord_c[seq_len(r)]
    if (any(col_cap[chosen] <= 0L)) {
      ok_init <- FALSE
      break
    }
    N_inc[i, chosen] <- 1L
    col_cap[chosen] <- col_cap[chosen] - 1L
  }
  if (ok_init) {
    conc <- tcrossprod(N_inc)
    diag(conc) <- 0L
    energy <- sum((conc[upper.tri(conc)] - lambda)^2)
    if (energy == 0) return(N_inc)

    for (restart in seq_len(12L)) {
      N_cur <- N_inc
      # Randomize initial switching
      for (sw in seq_len(b * 2L)) {
        rows <- sample.int(v, 2L)
        cols <- sample.int(b, 2L)
        if (N_cur[rows[1L], cols[1L]] == 1L && N_cur[rows[2L], cols[2L]] == 1L &&
            N_cur[rows[1L], cols[2L]] == 0L && N_cur[rows[2L], cols[1L]] == 0L) {
          N_cur[rows[1L], cols[1L]] <- 0L
          N_cur[rows[2L], cols[2L]] <- 0L
          N_cur[rows[1L], cols[2L]] <- 1L
          N_cur[rows[2L], cols[1L]] <- 1L
        }
      }
      conc <- tcrossprod(N_cur)
      cur_e <- sum((conc[upper.tri(conc)] - lambda)^2)
      if (cur_e == 0) return(N_cur)

      temp <- 1.5
      max_swaps <- 8000L
      for (step in seq_len(max_swaps)) {
        rows <- sample.int(v, 2L)
        cols <- sample.int(b, 2L)
        r1 <- rows[1L]
        r2 <- rows[2L]
        c1 <- cols[1L]
        c2 <- cols[2L]
        if (!(N_cur[r1, c1] == 1L && N_cur[r2, c2] == 1L &&
              N_cur[r1, c2] == 0L && N_cur[r2, c1] == 0L)) {
          if (N_cur[r1, c2] == 1L && N_cur[r2, c1] == 1L &&
              N_cur[r1, c1] == 0L && N_cur[r2, c2] == 0L) {
            tmp <- c1
            c1 <- c2
            c2 <- tmp
          } else {
            next
          }
        }
        # Evaluate delta energy from rectangle swap (r1,c1)->0, (r2,c2)->0, (r1,c2)->1, (r2,c1)->1
        # Only concurrences involving r1 or r2 (excluding pair (r1,r2)) change!
        N_try <- N_cur
        N_try[r1, c1] <- 0L
        N_try[r2, c2] <- 0L
        N_try[r1, c2] <- 1L
        N_try[r2, c1] <- 1L
        conc_try <- tcrossprod(N_try)
        new_e <- sum((conc_try[upper.tri(conc_try)] - lambda)^2)
        if (new_e == 0) return(N_try)
        de <- new_e - cur_e
        if (de <= 0 || stats::runif(1L) < exp(-de / temp)) {
          N_cur <- N_try
          cur_e <- new_e
        }
        temp <- temp * 0.9993
      }
    }
  }
  NULL
}

#' Generate a Balanced Incomplete Block Design (BIBD)
#'
#' @description
#' Constructs and randomizes a Balanced Incomplete Block Design
#' \eqn{\mathrm{BIBD}(v, b, r, k, \lambda)} with strict algebraic and
#' combinatorial existence verification.
#'
#' @details
#' Enforces all necessary BIBD conditions prior to construction:
#' \enumerate{
#'   \item \eqn{2 \le k < v}, with positive integer \eqn{b, r, \lambda}.
#'   \item \eqn{v r = b k = N}.
#'   \item \eqn{\lambda (v - 1) = r (k - 1)}.
#'   \item Fisher's inequality: \eqn{b \ge v}.
#'   \item Bruck-Ryser-Chowla theorem for symmetric designs (\eqn{v = b}).
#' }
#' Once constructed, the incidence matrix \eqn{N_{\mathrm{inc}} \in \{0,1\}^{v \times b}}
#' is verified identically against \eqn{N_{\mathrm{inc}} N_{\mathrm{inc}}^T =
#' (r - \lambda)I_v + \lambda J_v}. Any infeasible parameter specification raises
#' an explicit error rather than returning an unbalanced design.
#'
#' @param treatments An \code{agri_treatments} object or integer \eqn{v \ge 3}.
#' @param k Integer block size (\eqn{2 \le k < v}).
#' @param b Optional integer number of blocks.
#' @param r Optional integer number of replicates per treatment.
#' @param lambda Optional integer pairwise concurrence.
#' @param field Optional \code{agri_field} object of size \eqn{b \cdot k}. When
#'   \code{NULL}, creates a \eqn{b \times k} field grid (each row is a block).
#' @param block_rows Optional tile height if mapping onto a general rectangular
#'   \code{field} (defaults to \code{1L} when \code{field$nrows == b && field$ncols == k}).
#' @param block_cols Optional tile width if mapping onto a general rectangular
#'   \code{field}.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with \code{design_type = "bibd"}.
#'
#' @references
#' Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
#' John Wiley & Sons.
#'
#' @examples
#' d_fano <- design_bibd(treatments = 7, k = 3, b = 7, seed = 101)
#' print(d_fano)
#'
#' d_6 <- design_bibd(treatments = 6, k = 3, lambda = 2, seed = 101)
#' print(d_6)
#' @export
design_bibd <- function(treatments,
                        k,
                        b = NULL,
                        r = NULL,
                        lambda = NULL,
                        field = NULL,
                        block_rows = NULL,
                        block_cols = NULL,
                        seed = NULL) {
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  v <- treatments$n_treatments
  if (v < 3L) {
    stop("BIBD requires v >= 3 treatments.", call. = FALSE)
  }
  if (!is.numeric(k) || length(k) != 1L || k != floor(k) || k < 2L || k >= v) {
    stop(sprintf("BIBD block size `k` must be an integer satisfying 2 <= k < v (%d).", v),
         call. = FALSE)
  }
  k <- as.integer(k)

  # Resolve (b, r, lambda) from supplied parameter(s)
  if (!is.null(lambda)) {
    if (!is.numeric(lambda) || length(lambda) != 1L || lambda < 1 || lambda != floor(lambda)) {
      stop("`lambda` must be a positive integer.", call. = FALSE)
    }
    lambda <- as.integer(lambda)
    if ((lambda * (v - 1L)) %% (k - 1L) != 0L) {
      stop(sprintf("Infeasible BIBD: lambda*(v-1) = %d is not divisible by k-1 = %d.",
                   lambda * (v - 1L), k - 1L), call. = FALSE)
    }
    r_calc <- (lambda * (v - 1L)) %/% (k - 1L)
    if ((v * r_calc) %% k != 0L) {
      stop(sprintf("Infeasible BIBD: v*r = %d is not divisible by k = %d.", v * r_calc, k),
           call. = FALSE)
    }
    b_calc <- (v * r_calc) %/% k
  } else if (!is.null(r)) {
    if (!is.numeric(r) || length(r) != 1L || r < 1 || r != floor(r)) {
      stop("`r` must be a positive integer.", call. = FALSE)
    }
    r_calc <- as.integer(r)
    if ((r_calc * (k - 1L)) %% (v - 1L) != 0L) {
      stop(sprintf("Infeasible BIBD: r*(k-1) = %d is not divisible by v-1 = %d.",
                   r_calc * (k - 1L), v - 1L), call. = FALSE)
    }
    if ((v * r_calc) %% k != 0L) {
      stop(sprintf("Infeasible BIBD: v*r = %d is not divisible by k = %d.", v * r_calc, k),
           call. = FALSE)
    }
    lambda <- (r_calc * (k - 1L)) %/% (v - 1L)
    b_calc <- (v * r_calc) %/% k
  } else if (!is.null(b)) {
    if (!is.numeric(b) || length(b) != 1L || b < 1 || b != floor(b)) {
      stop("`b` must be a positive integer.", call. = FALSE)
    }
    b_calc <- as.integer(b)
    if ((b_calc * k) %% v != 0L) {
      stop(sprintf("Infeasible BIBD: b*k = %d is not divisible by v = %d.", b_calc * k, v),
           call. = FALSE)
    }
    r_calc <- (b_calc * k) %/% v
    if ((r_calc * (k - 1L)) %% (v - 1L) != 0L) {
      stop(sprintf("Infeasible BIBD: r*(k-1) = %d is not divisible by v-1 = %d.",
                   r_calc * (k - 1L), v - 1L), call. = FALSE)
    }
    lambda <- (r_calc * (k - 1L)) %/% (v - 1L)
  } else {
    stop("Provide at least one of `b`, `r`, or `lambda` to specify the BIBD.", call. = FALSE)
  }

  if (!is.null(b) && as.integer(b) != b_calc) {
    stop(sprintf("Inconsistent BIBD parameters: supplied b=%d contradicts implied b=%d.",
                 as.integer(b), b_calc), call. = FALSE)
  }
  if (!is.null(r) && as.integer(r) != r_calc) {
    stop(sprintf("Inconsistent BIBD parameters: supplied r=%d contradicts implied r=%d.",
                 as.integer(r), r_calc), call. = FALSE)
  }
  b <- b_calc
  r <- r_calc

  if (b < v) {
    stop(sprintf("Infeasible BIBD: Fisher's inequality violated (b=%d < v=%d).", b, v),
         call. = FALSE)
  }
  if (v == b && !check_brc_condition(v, k, lambda)) {
    stop(sprintf(
      "Infeasible symmetric BIBD (%d, %d, %d, %d, %d): violates Bruck-Ryser-Chowla theorem.",
      v, b, r, k, lambda
    ), call. = FALSE)
  }

  N_tot <- b * k
  if (is.null(field)) {
    field <- create_field_grid(nrows = b, ncols = k)
    br <- 1L
    bc <- k
  } else {
    if (!inherits(field, "agri_field") || !isTRUE(field$is_rectangular)) {
      stop("`field` must be a complete rectangular `agri_field` object.", call. = FALSE)
    }
    if (field$n_plots != N_tot) {
      stop(sprintf("Field has %d plots, but BIBD(%d,%d,%d,%d,%d) requires %d plots.",
                   field$n_plots, v, b, r, k, lambda, N_tot), call. = FALSE)
    }
    if (!is.null(block_rows) && !is.null(block_cols)) {
      br <- as.integer(block_rows)
      bc <- as.integer(block_cols)
      if (br * bc != k || field$nrows %% br != 0L || field$ncols %% bc != 0L) {
        stop("Supplied (`block_rows`, `block_cols`) must satisfy br*bc == k and tile `field`.",
             call. = FALSE)
      }
    } else {
      divs <- seq_len(k)[k %% seq_len(k) == 0L]
      valid <- divs[(field$nrows %% divs == 0L) & (field$ncols %% (k %/% divs) == 0L)]
      if (length(valid) == 0L) {
        stop(sprintf("Cannot tile %d x %d field into contiguous blocks of size k=%d.",
                     field$nrows, field$ncols, k), call. = FALSE)
      }
      br <- valid[1L]
      bc <- k %/% br
    }
  }

  N_inc <- with_reproducible_seed(seed, solve_bibd_incidence(v, b, r, k, lambda))
  if (is.null(N_inc)) {
    stop(sprintf(
      "No BIBD(%d, %d, %d, %d, %d) incidence matrix could be constructed.",
      v, b, r, k, lambda
    ), call. = FALSE)
  }

  # Strict mathematical identity verification
  NNt <- tcrossprod(N_inc)
  expected_NNt <- (r - lambda) * diag(v) + lambda * matrix(1L, nrow = v, ncol = v)
  if (!identical(as.integer(NNt), as.integer(expected_NNt)) ||
      !all(rowSums(N_inc) == r) || !all(colSums(N_inc) == k)) {
    stop("Internal BIBD incidence verification failed N N^T = (r-lambda)I + lambda J.",
         call. = FALSE)
  }

  # Randomize blocks, plots within blocks, and treatment labels
  layout <- field$plots
  n_bc <- field$ncols %/% bc
  blk_r_idx <- ((layout$row - 1L) %/% br) + 1L
  blk_c_idx <- ((layout$col - 1L) %/% bc) + 1L
  block_id <- (blk_r_idx - 1L) * n_bc + blk_c_idx

  trt_idx <- with_reproducible_seed(seed, {
    blk_perm <- sample.int(b)
    sym_perm <- sample.int(v)
    N_rand <- N_inc[sym_perm, blk_perm, drop = FALSE]
    out <- integer(N_tot)
    for (j in seq_len(b)) {
      trts_in_blk <- which(N_rand[, j] == 1L)
      pos <- which(block_id == j)
      out[pos] <- trts_in_blk[sample.int(k)]
    }
    out
  })

  layout$block <- factor(paste0("B", block_id), levels = paste0("B", seq_len(b)))
  layout$block_idx <- as.integer(block_id)
  layout$trt_idx <- trt_idx
  layout$treatment <- factor(treatments$labels[trt_idx], levels = treatments$labels)

  X_trt <- stats::model.matrix(~ factor(trt_idx, levels = seq_len(v)) - 1)
  X_nuis <- stats::model.matrix(~ layout$block)
  C_trt <- compute_reduced_info_matrix(X_trt, X_nuis)
  reps_vec <- rep(r, v)
  eff <- design_efficiency(C_trt, reps = reps_vec)

  new_agri_design(
    design_type = "bibd",
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      v = v, b = b, r = r, k = k, lambda = lambda,
      theoretical_A_efficiency = (v * (k - 1)) / (k * (v - 1)),
      block_rows = br,
      block_cols = bc,
      residual_df_intrablock = N_tot - b - v + 1L
    )
  )
}
