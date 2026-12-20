# ===========================================================================
# init-merge.R -- initial-support selection and optional neighbourhood merging.
# ===========================================================================

# Per-point k x k info from a (possibly b-scaled) storage column.
.point_info_R <- function(col, info_mode, k) {
  if (info_mode == 0L) tcrossprod(col)
  else { M <- matrix(col, k, k); 0.5 * (M + t(M)) }
}

# Information matrix of an index set with given weights, from scaled info_data
# (candidate contribution only; add infor0 outside for the combined matrix).
.info_ind_R <- function(idx, w, info_mode, info_data, k) {
  M <- matrix(0.0, k, k)
  for (i in seq_along(idx))
    M <- M + w[i] * .point_info_R(info_data[, idx[i]], info_mode, k)
  M
}

# Deterministic "minmax" start: for each covariate in turn, take the
# not-yet-chosen points with the smallest and largest value (and, if
# with_median, the median).  Returns row indices into X.
.deterministic_support_idx <- function(X, with_median) {
  n <- nrow(X); N <- ncol(X)
  selected <- integer(0)
  for (d in seq_len(N)) {
    rem <- setdiff(seq_len(n), selected)
    if (length(rem) == 0L) break
    rs <- rem[order(X[rem, d])]
    m  <- length(rs)
    picks <- if (with_median) c(rs[1L], rs[(m + 1L) %/% 2L], rs[m])
             else             c(rs[1L], rs[m])
    selected <- union(selected, picks)
  }
  selected
}

# General multiplicative algorithm for optimal design weights (Yu 2010,
# Ann. Statist. 38(3)).  Iterates w_i <- w_i * d_i^lambda / sum(w_j d_j^lambda),
# where d_i = tr(phi'(M) A_i) is the criterion sensitivity, and returns the weight
# vector over all N candidate columns.  Covers, via `wb` (the v x k quantity-of-
# interest matrix) and `pp`:
#   pp == 0 (D / D_A):  phi'(M) = M^-1 wb' (wb M^-1 wb')^-1 wb M^-1 ,  lambda = 1
#   pp == 1 (A / A_A):  phi'(M) = M^-1 wb' wb M^-1 ,                   lambda = 1/2
# and an existing-design offset via `infor0` (M = infor0 + sum_i w_i A_i); the
# stopping bound is the running mu = sum_j w_j d_j (= v for full-D no-offset).
# `wb = NULL` means full-parameter D-optimality (wb = I), which keeps a fast path
# used by the D-optimal warm start (init_method = "MA") and D-optimal solver.
# `info_data` and `infor0` are the already b-scaled inputs from the callers.
.multiplicative_weights <- function(info_data, info_mode, k, infor0,
                                    wb = NULL, pp = 0L,
                                    max_iter = 100L, tol = 1e-8,
                                    details = FALSE) {
  N <- ncol(info_data)
  full_D <- is.null(wb) && pp == 0L             # wb = I, D-optimality: fast path
  if (is.null(wb)) wb <- diag(k)
  wb <- as.matrix(wb)
  lambda <- if (pp == 0L) 1.0 else 0.5
  w <- rep(1 / N, N)
  d <- rep(NA_real_, N); iter <- 0L; singular <- FALSE
  for (it in seq_len(max_iter)) {
    iter <- it
    # M = infor0 + sum_i w_i A_i   (info_data columns are already b-scaled)
    if (info_mode == 0L) M <- infor0 + info_data %*% (t(info_data) * w)
    else { M <- infor0 + matrix(info_data %*% w, k, k); M <- 0.5 * (M + t(M)) }
    Mi <- tryCatch(solve(M), error = function(e) { .rethrow_if_timeout(e); NULL })
    if (is.null(Mi)) { singular <- TRUE; break }
    # criterion gradient C = phi'(M); sensitivity d_i = tr(C A_i)
    if (full_D) {
      C <- Mi
    } else {
      WMi <- wb %*% Mi                          # v x k = wb M^-1
      if (pp == 0L) {
        Si <- tryCatch(solve(WMi %*% t(wb)),                        # (wb M^-1 wb')^-1
                       error = function(e) { .rethrow_if_timeout(e); NULL })
        if (is.null(Si)) { singular <- TRUE; break }
        C <- crossprod(WMi, Si %*% WMi)         # k x k
      } else {
        C <- crossprod(WMi)                     # k x k = M^-1 wb' wb M^-1
      }
    }
    if (info_mode == 0L) d <- colSums(info_data * (C %*% info_data))  # f_i' C f_i
    else                 d <- as.numeric(as.numeric(C) %*% info_data)  # tr(C A_i)
    d[d < 0] <- 0
    mu <- sum(w * d)                            # equivalence-theorem bound
    if (!is.finite(mu) || mu <= 0) { singular <- TRUE; break }
    # Stop on the ABSOLUTE equivalence-theorem gap: verify_equiv reports
    # max_d = coeff * (max(d) - mu), so max(d) - mu <= tol guarantees the
    # certified max_d <= tol (coeff <= 1).  A relative rule would overshoot by a
    # factor mu (= v), leaving the design just short of certification.
    if (max(d) - mu <= tol) {
      w <- w * d^lambda / sum(w * d^lambda)     # one more clean-up step
      break
    }
    dl <- d^lambda
    sdl <- sum(w * dl)
    if (!is.finite(sdl) || sdl <= 0) { singular <- TRUE; break }
    w <- w * dl / sdl
  }
  if (details) list(w = w, d = d, iter = iter, singular = singular) else w
}

# Direct multiplicative-algorithm solver on a fixed candidate grid.  Runs the
# general multiplicative algorithm (see .multiplicative_weights) to convergence
# and returns its design -- the stopping rule max_i d_i <= mu IS the equivalence-
# theorem certificate, so no OWEA exchange engine is needed.  Returns the same
# list shape as optimal_design()'s solve_prepared() (support / weights /
# criterion / max_d / converged / iterations, plus a `singular` flag so the caller
# can fall back to OWEA).  Handles D- and A-optimality (`pp`), any quantity of
# interest (`wb`), and an existing design (`infor0`), all via the already b-scaled
# `scaled` information.  The reported criterion / max_d come from the same
# criterion_cpp / verify_equiv_cpp used by the OWEA path.
.ma_solve <- function(X, scaled, info_mode, k, wb, pp, infor0, eps0, max_iter) {
  mw <- .multiplicative_weights(scaled, info_mode, k, infor0, wb = wb, pp = pp,
                                max_iter = max_iter, tol = eps0, details = TRUE)
  w <- mw$w
  if (mw$singular)                              # let the caller fall back to OWEA
    return(list(support = X[0, , drop = FALSE], weights = numeric(0),
                criterion = Inf, max_d = Inf, converged = FALSE,
                iterations = mw$iter, singular = TRUE))
  # Drop numerically-negligible weights and renormalise, but only as far as the
  # design stays certified: for sharply-peaked weight distributions (e.g. subset
  # criteria) an aggressive threshold drops meaningful support and breaks
  # optimality.  Try increasingly-complete supports until the equivalence check
  # passes (or use all positive weights).  No weight re-optimisation is needed --
  # the multiplicative weights are already (near-)optimal.
  wmax <- max(w)
  keep <- which(w > 0); w_sel <- w[keep] / sum(w[keep]); ve <- NULL
  for (thr in c(1e-6, 1e-9, 1e-12, 0)) {
    keep  <- which(w > thr * wmax)
    w_sel <- w[keep] / sum(w[keep])
    opt_infor <- infor0 + .info_ind_R(keep, w_sel, info_mode, scaled, k)
    ve <- verify_equiv_cpp(as.integer(pp), as.matrix(wb), as.integer(info_mode),
                           scaled, opt_infor, as.matrix(infor0))
    if (ve$max_d <= eps0) break
  }
  crit <- criterion_cpp(as.integer(pp), as.integer(keep), as.numeric(w_sel),
                        as.integer(info_mode), scaled, as.matrix(wb),
                        as.matrix(infor0))
  # A design can look certified (max_d <= eps0 through the pseudo-inverse) and
  # still have no usable criterion value: a singular c-optimal design, where
  # c'M^-c is undefined, gives -Inf / NaN here on some platforms.  Report it as
  # singular so that the caller falls back to the OWEA engine.
  if (!is.finite(crit))
    return(list(support = X[0, , drop = FALSE], weights = numeric(0),
                criterion = Inf, max_d = Inf, converged = FALSE,
                iterations = mw$iter, singular = TRUE))
  list(support = X[keep, , drop = FALSE], weights = w_sel,
       criterion = crit, max_d = ve$max_d, converged = ve$max_d <= eps0,
       iterations = mw$iter, singular = FALSE)
}

# 1-based initial support indices for the unified engine.  Returns integer(0)
# to let the C++ engine run IBOSS (vector mode default).
.initial_support_idx <- function(X, info_mode, info_data, k, infor0,
                                 init_method = "auto", max_tries = 50L,
                                 ma_max_iter = 100L) {
  if (identical(tolower(init_method), "ma")) init_method <- "MA"
  if (identical(init_method, "auto"))
    init_method <- if (info_mode == 0L) "iboss" else "minmax"
  if (identical(init_method, "iboss")) {
    if (info_mode != 0L)
      stop("init_method = \"iboss\" is only available for information-vector ",
           "input; use \"minmax\" for information-matrix input.", call. = FALSE)
    return(integer(0))                          # C++ runs IBOSS
  }
  if (!init_method %in% c("minmax", "minmaxmedian", "random", "MA"))
    stop("init_method must be one of \"auto\", \"iboss\", \"minmax\", ",
         "\"minmaxmedian\", \"random\", \"MA\".", call. = FALSE)

  n <- nrow(X)
  ok <- function(idx) {
    idx <- unique(idx)
    if (length(idx) < 1L) return(NULL)
    w  <- rep(1 / length(idx), length(idx))
    Ic <- infor0 + .info_ind_R(idx, w, info_mode, info_data, k)
    if (.nonsingular_info(Ic)) idx else NULL
  }

  if (init_method == "MA") {
    w   <- .multiplicative_weights(info_data, info_mode, k, infor0,
                                   max_iter = ma_max_iter)
    ord <- order(w, decreasing = TRUE)
    npk <- min(k + 1L, n)
    idx <- ok(ord[seq_len(npk)])
    if (!is.null(idx)) return(idx)
    # The top-(k+1) set can be rank-deficient (e.g. a pure-corner design for a
    # model with quadratic terms, where every x_i^2 collapses onto the intercept).
    # Rather than fall back to the fragile random search, greedily extend down the
    # MA weight order -- accumulating the (equal-weight) information incrementally
    # -- until the combined matrix is non-singular.  This is deterministic and
    # succeeds whenever the full candidate set has full rank.
    if (npk < n) {
      S <- matrix(0.0, k, k)
      for (j in seq_len(npk)) S <- S + .point_info_R(info_data[, ord[j]], info_mode, k)
      for (j in seq.int(npk + 1L, n)) {
        S  <- S + .point_info_R(info_data[, ord[j]], info_mode, k)
        Ic <- infor0 + S / j
        if (.nonsingular_info(Ic)) return(ord[seq_len(j)])
      }
    }
    # extremely rare (full set singular): fall through to the shared fallbacks.
  }

  if (!init_method %in% c("random", "MA")) {
    idx <- ok(.deterministic_support_idx(X, with_median = (init_method == "minmaxmedian")))
    if (!is.null(idx)) return(idx)
  }
  n_init <- min(k + 1L, n)
  idx <- ok(round(seq(1, n, length.out = n_init)))
  if (!is.null(idx)) return(idx)
  for (t in seq_len(max_tries)) {
    idx <- ok(sort(sample.int(n, n_init, replace = TRUE)))
    if (!is.null(idx)) return(idx)
  }
  # None of the quick choices is non-singular: build a start by construction.
  # It succeeds whenever the candidate set carries a non-singular design at all,
  # so an error below is a statement about the candidate set, not about luck.
  gs <- .greedy_support_idx(info_mode, info_data, k, infor0)
  if (length(gs$idx)) return(gs$idx)
  with0 <- if (any(infor0 != 0)) " and the existing design" else ""
  if (gs$rank < k)
    stop(sprintf(paste0(
      "Could not find a non-singular starting design: the %d candidate points%s ",
      "together give an information matrix of rank %d, but the model has %d ",
      "parameters. The candidate points have too few distinct covariate values ",
      "for this model, or a parameter is not estimable in the design region. Use ",
      "a finer grid (a smaller first step; more 'init_levels' with ",
      "continuous = TRUE) or a larger candidate set."), n, with0, gs$rank, k),
      call. = FALSE)
  stop(sprintf(paste0(
    "Could not find a non-singular starting design: the model is too ",
    "ill-conditioned in this parametrisation. The information matrix of all %d ",
    "candidate points%s has reciprocal condition number %.1e after scaling to ",
    "unit diagonal. Use a better-conditioned parametrisation, for example an ",
    "orthogonal polynomial basis."), n, with0, gs$rcond),
    call. = FALSE)
}

# Is an information matrix non-singular, as far as a starting design goes?
# The matrix is scaled to unit diagonal first, D M D with D = diag(M)^(-1/2),
# and the test is the reciprocal condition number of the scaled matrix.  This
# does not depend on the units of the covariates or on the scale of the
# parameters, and it is the quantity that decides whether a Cholesky
# factorisation of M (the engine's inverse) is accurate.  Truly singular
# designs give 1e-15 or less; `tol` leaves three orders of magnitude above that.
# (The test used before, det(M) > 1e-20 && rcond(M) > 1e-14, was an absolute
# one.  It rejected every design of a well-posed but badly scaled model -- a
# polynomial of degree 9 in the monomial basis, a quadratic in a covariate on
# [0, 1e-4] -- so that no starting design could be found for such a model.)
.nonsingular_info <- function(M, tol = 1e-12) {
  M <- as.matrix(M)
  d <- diag(M)
  if (!all(is.finite(M)) || any(d <= 0)) return(FALSE)
  s  <- 1 / sqrt(d)
  rc <- tryCatch(rcond(M * tcrossprod(s)),
                 error = function(e) { .rethrow_if_timeout(e); 0 })
  isTRUE(rc > tol)
}

# Information matrix of ALL candidate columns with equal weights (the candidate
# contribution only; add infor0 outside).
.mean_info <- function(info_data, info_mode, k) {
  M <- if (info_mode == 0L) tcrossprod(info_data) / ncol(info_data)
       else matrix(rowMeans(info_data), k, k)
  0.5 * (M + t(M))
}

# A starting support by construction, for use when the quick choices (minmax,
# equally spaced, random) are all singular: greedy rank building, the analogue
# for information matrices of a QR factorisation with column pivoting.  The
# parameters are scaled by the diagonal of the information of ALL candidates
# (so the choice is scale-free); an existing design covers its own directions
# from the start.  At each step the candidate with the most information in the
# directions not yet covered, tr(P A_i) with P the projector on them, joins the
# support and its directions are removed from P.  At most k points are chosen.
# Returns list(idx, rank, rcond): idx is integer(0) when the candidates do not
# cover all k directions (rank < k: NO non-singular design exists on the
# candidate set) or when even the chosen support is numerically singular;
# rank and rcond describe the scaled information of all candidates together.
.greedy_support_idx <- function(info_mode, info_data, k, infor0) {
  out  <- list(idx = integer(0), rank = 0L, rcond = 0)
  Mall <- infor0 + .mean_info(info_data, info_mode, k)
  d    <- diag(Mall)
  if (!all(is.finite(Mall))) return(out)
  if (any(d <= 0)) { out$rank <- as.integer(min(sum(d > 0), k - 1L)); return(out) }
  s   <- 1 / sqrt(d)
  SS  <- tcrossprod(s)                       # scaling: (D M D)[a, b] = s_a M[a, b] s_b
  ev  <- eigen(Mall * SS, symmetric = TRUE, only.values = TRUE)$values
  out$rank  <- as.integer(sum(ev > 1e-12 * max(ev)))
  out$rcond <- tryCatch(rcond(Mall * SS),
                        error = function(e) { .rethrow_if_timeout(e); 0 })
  # scaled trace of every candidate: the yardstick for "adds something"
  tr_all <- if (info_mode == 0L) colSums(info_data^2 * s^2)
            else as.numeric(as.numeric(diag(s^2, k)) %*% info_data)
  # directions an existing design already covers
  Q <- matrix(0, k, 0L)
  if (any(infor0 != 0)) {
    e0 <- eigen(0.5 * (infor0 + t(infor0)) * SS, symmetric = TRUE)
    Q  <- e0$vectors[, e0$values > 1e-8, drop = FALSE]
  }
  idx <- integer(0)
  while (ncol(Q) < k) {
    P  <- diag(k) - tcrossprod(Q)
    Pw <- P * SS                                              # D P D
    gain <- if (info_mode == 0L) colSums(info_data * (Pw %*% info_data))
            else as.numeric(as.numeric(Pw) %*% info_data)     # tr(P D A_i D)
    gain[!is.finite(gain)] <- -Inf
    i <- which.max(gain)
    floor_i <- 1e-12 * max(tr_all[i], .Machine$double.xmin)   # rounding level of this point
    if (!length(i) || !(gain[i] > floor_i)) break             # nothing left to add
    C  <- P %*% (.point_info_R(info_data[, i], info_mode, k) * SS) %*% P
    ec <- eigen(0.5 * (C + t(C)), symmetric = TRUE)
    # a new point brings its clear directions; a point chosen again (it alone
    # covers a weak direction) brings all that is left of it
    keep <- ec$values > max(floor_i, if (i %in% idx) 0 else 1e-6 * ec$values[1L])
    keep[1L] <- TRUE
    idx <- union(idx, i)
    Q   <- qr.Q(qr(cbind(Q, ec$vectors[, keep, drop = FALSE])))
    if (ncol(Q) > k) Q <- Q[, seq_len(k), drop = FALSE]
  }
  if (ncol(Q) < k || !length(idx)) {
    # an existing design that covers everything: one candidate is enough
    if (ncol(Q) >= k && ncol(info_data) > 0L) idx <- which.max(tr_all) else return(out)
  }
  w  <- rep(1 / length(idx), length(idx))
  Ic <- infor0 + .info_ind_R(idx, w, info_mode, info_data, k)
  if (.nonsingular_info(Ic)) out$idx <- as.integer(idx)
  out
}

#' Build an initial support for a design problem (information-matrix model).
#'
#' Convenience wrapper kept for compatibility: returns a starting design whose
#' combined information matrix is non-singular.
#'
#' @param prob a \code{DesignProblem}.
#' @param init_method one of \code{"minmax"} (default), \code{"minmaxmedian"},
#'   \code{"random"}, \code{"iboss"}, \code{"MA"}, \code{"auto"}. \code{"MA"} runs
#'   a multiplicative algorithm (equal-weight start, D-optimality) and keeps the
#'   \code{k + 1} highest-weight points as the initial support.
#' @param max_tries number of random subsets to try in the fallback.
#' @param ma_max_iter maximum number of multiplicative-algorithm iterations when
#'   \code{init_method = "MA"} (default 100); ignored by the other methods.
#' @return list with elements \code{support} and \code{weights}.
#' @export
initial_support <- function(prob, init_method = "minmax", max_tries = 50L,
                            ma_max_iter = 100L) {
  idx <- .initial_support_idx(prob$X, prob$info_mode, prob$info_data, prob$k,
                              prob$infor0, init_method, max_tries, ma_max_iter)
  if (length(idx) == 0L)
    idx <- .initial_support_idx(prob$X, prob$info_mode, prob$info_data, prob$k,
                                prob$infor0, "minmax", max_tries, ma_max_iter)
  list(support = prob$X[idx, , drop = FALSE],
       weights = rep(1 / length(idx), length(idx)))
}

#' Merge support points whose Euclidean distance is below \code{atol}.
#'
#' Iterative weighted-centroid merge: any two points closer than \code{atol}
#' are replaced by their weight-weighted average, with the weights pooled;
#' repeats until no further merge is possible.
#'
#' @param support \eqn{m \times N} matrix of support points (one per row).
#' @param weights numeric vector of length m.
#' @param atol distance threshold below which two points are merged.
#' @return list with the merged \code{support} and \code{weights}.
#' @export
merge_close_points <- function(support, weights, atol = 1e-2) {
  support <- as.matrix(support)
  changed <- TRUE
  while (changed && nrow(support) > 1L) {
    changed <- FALSE
    n <- nrow(support)
    for (i in seq_len(n - 1L)) {
      for (j in (i + 1L):n) {
        d <- sqrt(sum((support[i, ] - support[j, ])^2))
        if (d < atol) {
          w_new <- weights[i] + weights[j]
          support[i, ] <- (weights[i] * support[i, ] +
                           weights[j] * support[j, ]) / w_new
          weights[i] <- w_new
          support <- support[-j, , drop = FALSE]
          weights <- weights[-j]
          changed <- TRUE
          break
        }
      }
      if (changed) break
    }
  }
  list(support = support, weights = weights)
}
