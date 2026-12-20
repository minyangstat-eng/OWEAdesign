# optimal_design() multistage / partial-parameter / robustness.

test_that("multistage logistic GLM A-optimal converges", {
  res <- suppressWarnings(optimal_design(info_matrix = logistic_info,
                        design_box = list(c(-2,2), c(-1,1), c(-3,3)),
                        step_sequence = c(0.2, 0.1, 0.05, 0.02, 0.01),
                        p = 1))
  expect_true(res$converged)
  expect_lte(res$max_d, 1e-6)
  expect_lt(abs(sum(res$weights) - 1), 1e-8)
  expect_equal(ncol(as.matrix(res$support)), 3L)
  expect_true(is.finite(res$criterion))
})

test_that("subset == grad_g in optimal_design()", {
  seq5 <- c(0.05, 0.02, 0.01, 0.005, 0.002, 0.001)
  res_sub <- suppressWarnings(optimal_design(info_matrix = biexp_info, design_box = list(c(0, 3)),
                            step_sequence = seq5, p = 1, theta = theta_biexp,
                            subset = c(2, 4)))
  gg <- function(th) matrix(c(0,1,0,0, 0,0,0,1), nrow = 2, byrow = TRUE)
  res_gg <- suppressWarnings(optimal_design(info_matrix = biexp_info, design_box = list(c(0, 3)),
                           step_sequence = seq5, p = 1, theta = theta_biexp,
                           grad_g = gg))
  expect_true(res_sub$converged)
  expect_lte(res_sub$max_d, 1e-6)
  expect_lt(abs(res_sub$criterion - res_gg$criterion), 1e-6)
})

test_that("singular subset problem does not crash (pseudo-inverse path)", {
  hard <- suppressWarnings(try(owea(DesignProblem(X = make_grid(c(-2,-1,-3), c(2,1,3), 0.5),
                                 theta = c(1, -0.5, 0.5, 1), p = 1,
                                 info_matrix = logistic_info, subset = c(2, 4)),
                   max_outer = 40L), silent = TRUE))
  expect_false(inherits(hard, "try-error"))
  expect_true(is.finite(hard$criterion))
})

test_that("init_method strategies reach the same optimum", {
  Xg <- make_grid(c(-2, -1, -3), c(2, 1, 3), 0.4)
  crit <- vapply(c("minmax", "minmaxmedian", "random", "MA"), function(m) {
    r <- owea(DesignProblem(X = Xg, theta = c(1,-0.5,0.5,1), p = 0,
                            info_matrix = logistic_info), init_method = m)
    c(conv = as.numeric(isTRUE(r$converged)), crit = r$criterion)
  }, numeric(2))
  expect_true(all(crit["conv", ] == 1))
  expect_lt(diff(range(crit["crit", ])), 1e-6)
  expect_error(owea(DesignProblem(X = Xg, theta = c(1,-0.5,0.5,1), p = 0,
                                  info_matrix = logistic_info),
                    init_method = "bogus"))
})

test_that("init_method = 'MA' warm-starts a higher-dimensional quadratic model", {
  skip_on_cran()   # ~24 s
  # the second-order linear model from the user report (identity link).
  args <- list(x = c(1, 2, 3, 4, 5),
               xx = c(11,12,13,14,15,22,23,24,25,33,34,35,44,45,55),
               link = "identity",
               design_box = replicate(5, c(-1, 1), simplify = FALSE),
               step_sequence = c(1), p = 0, check_global = TRUE)
  res_ma <- suppressWarnings(do.call(optimal_design,
                                     c(args, list(init_method = "MA"))))
  res_mm <- suppressWarnings(do.call(optimal_design,
                                     c(args, list(init_method = "minmax"))))
  expect_true(res_ma$converged)
  expect_lt(abs(res_ma$criterion - res_mm$criterion), 1e-6)
  # 'MA' accepts a lower-case alias too.
  res_lc <- suppressWarnings(do.call(optimal_design,
                                     c(args, list(init_method = "ma"))))
  expect_lt(abs(res_lc$criterion - res_mm$criterion), 1e-6)
  # ma_max_iter is accepted and reaches the same optimum with a tiny cap.
  res_it <- suppressWarnings(do.call(optimal_design,
                              c(args, list(init_method = "MA", ma_max_iter = 5))))
  expect_true(res_it$converged)
  expect_lt(abs(res_it$criterion - res_mm$criterion), 1e-6)
})

test_that("solver = 'MA' solves D-optimality directly and matches OWEA", {
  args <- list(x = c(1, 2, 3, 4, 5),
               xx = c(11,12,13,14,15,22,23,24,25,33,34,35,44,45,55),
               link = "identity",
               design_box = replicate(5, c(-1, 1), simplify = FALSE),
               step_sequence = c(1), p = 0)
  res_ma <- suppressWarnings(do.call(optimal_design,
                                     c(args, list(solver = "MA"))))
  res_ow <- suppressWarnings(do.call(optimal_design,
                                     c(args, list(solver = "owea"))))
  expect_true(res_ma$converged)
  expect_lte(res_ma$max_d, 1e-6)
  expect_lt(abs(sum(res_ma$weights) - 1), 1e-8)
  expect_lt(abs(res_ma$criterion - res_ow$criterion), 1e-6)
  # "multiplicative" is an accepted alias.
  res_al <- suppressWarnings(do.call(optimal_design,
                              c(args, list(solver = "multiplicative"))))
  expect_lt(abs(res_al$criterion - res_ow$criterion), 1e-6)
  # unknown solver errors.
  expect_error(do.call(optimal_design, c(args, list(solver = "bogus"))))
})

test_that("solver = 'MA' certifies A-optimality, subset, grad_g (>= OWEA)", {
  skip_on_cran()   # ~6 s
  # Fixed candidate grid keeps it a single, deterministic solve.
  Xg <- make_grid(c(-2, -1, -3), c(2, 1, 3), 0.5)
  base <- list(info_matrix = logistic_info, candidate_set = Xg)
  gg <- function(th) matrix(c(0,1,0,0, 0,0,0,1), nrow = 2, byrow = TRUE)
  cases <- list(
    "A-opt full" = list(p = 1),
    "A subset"   = list(p = 1, subset = c(2, 4)),
    "D grad_g"   = list(p = 0, grad_g = gg))
  for (nm in names(cases)) {
    a <- c(base, cases[[nm]])
    r_ma <- suppressWarnings(do.call(optimal_design, c(a, list(solver = "MA"))))
    r_ow <- suppressWarnings(do.call(optimal_design, c(a, list(solver = "owea"))))
    expect_true(r_ma$converged, info = nm)
    expect_lte(r_ma$max_d, 1e-6)
    # a certified MA design is optimal, so no worse than OWEA (which can stall).
    expect_lte(r_ma$criterion, r_ow$criterion + 1e-5)
  }
})

test_that("solver = 'MA' matches OWEA with an existing design (n0 > 0)", {
  args <- list(x = c(1, 2, 3), xx = c(11, 22, 33), link = "identity",
               design_box = list(c(-1, 1), c(-1, 1), c(-1, 1)),
               step_sequence = c(1), p = 0,
               xi0_points = matrix(c(0,0,0, 1,1,1), nrow = 2, byrow = TRUE),
               xi0_weights = c(0.5, 0.5), n0 = 10, n1 = 20)
  r_ma <- suppressWarnings(do.call(optimal_design, c(args, list(solver = "MA"))))
  r_ow <- suppressWarnings(do.call(optimal_design, c(args, list(solver = "owea"))))
  expect_true(r_ma$converged)
  expect_lt(abs(r_ma$criterion - r_ow$criterion), 1e-5)
})

test_that("solver = 'MA' handles c-optimality (rank-1 wb) gracefully", {
  skip_on_cran()   # ~11 s
  # a single linear combination of parameters -> rank-1 wb.  c-optimal designs
  # are typically singular, which is outside MA's guaranteed-convergent class;
  # the solver must still run without error and return a finite design (falling
  # back to OWEA per grid when it cannot certify).
  args <- list(info_matrix = logistic_info,
               design_box = list(c(-2, 2), c(-1, 1), c(-3, 3)),
               step_sequence = c(0.2, 0.1), p = 0,
               grad_g = function(th) matrix(c(0, 1, -1, 0), nrow = 1))
  r_ma <- suppressWarnings(do.call(optimal_design, c(args, list(solver = "MA"))))
  if (!is.finite(r_ma$criterion)) {
    # diagnostics for a platform-dependent failure (seen on macOS CI only)
    r_ow <- suppressWarnings(do.call(optimal_design, c(args, list(solver = "owea"))))
    for (nm in c("MA", "OWEA")) {
      r <- if (nm == "MA") r_ma else r_ow
      cat(sprintf("\n[diag %s] criterion %s  converged %s  max_d %s  elfving_bound %s  elfving_gap %s  iterations %s\n",
                  nm, format(r$criterion), format(r$converged), format(r$max_d),
                  format(r$elfving_bound), format(r$elfving_gap),
                  paste(r$iterations, collapse = "/")))
      cat("[diag", nm, "] support / weights:\n")
      print(cbind(as.matrix(r$support), weight = r$weights))
      M <- tryCatch(design_information(r$support, r$weights, info_matrix = logistic_info),
                    error = function(e) NULL)
      if (!is.null(M)) { cat("[diag", nm, "] eigenvalues of M:\n"); print(eigen(M, symmetric = TRUE)$values) }
      cat("[diag", nm, "] La_version / BLAS:", La_version(), extSoftVersion()[["BLAS"]], "\n")
    }
  }
  expect_true(is.finite(r_ma$criterion))
  expect_true(nrow(as.matrix(r_ma$support)) >= 1L)
})

test_that("total_time is the whole call, times is the solver only", {
  skip_on_cran()   # ~6 s: builds a large grid on purpose
  # A grid big enough that building it costs more than solving on it: the two
  # numbers must then differ, and total_time must be the larger.
  f <- function(x, th) { q <- c(1, x[1], x[2], x[3]); e <- sum(q * th)
                         (exp(e / 2) / (1 + exp(e))) * q }
  th  <- c(0.2, 0.8, -0.6, 0.5)
  box <- list(x1 = c(-1, 1), x2 = c(-1, 1), x3 = c(-1, 1))

  wall <- system.time(
    r <- suppressWarnings(optimal_design(info_vector = f, theta = th, p = 0,
                                         design_box = box,
                                         step_sequence = 0.02)))[3]
  expect_true(is.finite(r$total_time))
  # it tracks the call's wall clock, not the solver alone
  expect_lte(r$total_time, wall + 0.05)
  expect_gte(r$total_time, sum(r$times))
  # and on this grid the untimed work (grid build, model evaluation) is real
  expect_gt(r$total_time, sum(r$times))

  # the per-stage vector is untouched: one entry per stage of the sequence
  m <- suppressWarnings(optimal_design(info_vector = f, theta = th, p = 0,
                                       design_box = box,
                                       step_sequence = c(0.5, 0.2, 0.05)))
  expect_length(m$times, 3L)
  expect_length(m$grid_sizes, 3L)
  expect_gte(m$total_time, sum(m$times))

  # check_global's verification is inside the call, so it counts too
  g <- suppressWarnings(optimal_design(info_vector = f, theta = th, p = 0,
                                       design_box = box,
                                       step_sequence = c(0.5, 0.2, 0.05),
                                       check_global = TRUE))
  expect_gte(g$total_time, sum(g$times))

  # the candidate_set path reports a whole-call time as well
  Xg <- candidate_grid(box, 0.1)
  s <- suppressWarnings(optimal_design(info_vector = f, theta = th, p = 0,
                                       candidate_set = Xg))
  expect_true(is.finite(s$total_time))
  expect_gte(s$total_time, sum(s$times))
})

# ---- auto warm start: the coarse grid it is solved on ------------------------
# Orthonormal Legendre polynomials P_0, ..., P_{k-1} on [-1, 1]: polynomial
# regression of degree k - 1 with a well-scaled information matrix.
legendre_vec <- function(x, k) {
  P <- numeric(k); P[1] <- 1
  if (k > 1) P[2] <- x
  if (k > 2) for (j in 2:(k - 1))
    P[j + 1] <- ((2 * j - 1) * x * P[j] - (j - 1) * P[j - 1]) / j
  P * sqrt(2 * (0:(k - 1)) + 1)
}

test_that("the warm-start grid has at least k + 1 points, each covariate over its own range", {
  wg <- OWEAdesign:::.warm_start_grid
  # one covariate: 7 levels as long as they give k + 1 points, then k + 1 levels
  g <- wg(-1, 1, FALSE, NA_integer_, k = 6)
  expect_equal(g$levels, 7L); expect_equal(g$n, 7); expect_equal(g$step, 2 / 6)
  g <- wg(-1, 1, FALSE, NA_integer_, k = 7)
  expect_equal(g$levels, 8L); expect_equal(g$n, 8); expect_equal(g$step, 2 / 7)
  g <- wg(-1, 1, FALSE, NA_integer_, k = 9)
  expect_equal(g$levels, 10L); expect_equal(g$n, 10); expect_equal(g$step, 2 / 9)
  # two covariates with very different ranges: 7 levels each
  g <- wg(c(0, 0), c(20, 1), c(FALSE, FALSE), c(NA_integer_, NA_integer_), k = 4)
  expect_equal(g$n, 49); expect_equal(g$step, c(20, 1) / 6)
  # a factor keeps all its levels and does not set the step of a continuous covariate
  g <- wg(c(0, 1), c(1, 10), c(FALSE, TRUE), c(NA_integer_, 10L), k = 12)
  expect_equal(g$levels, 7L); expect_equal(g$n, 70); expect_equal(g$step[1], 1 / 6)
  # more levels when 7 levels times the factor levels are fewer than k + 1 points
  g <- wg(c(0, 1), c(1, 2), c(FALSE, TRUE), c(NA_integer_, 2L), k = 20)
  expect_equal(g$levels, 11L); expect_equal(g$n, 22)
  # a covariate of zero range has a single level
  g <- wg(c(0, 3), c(1, 3), c(FALSE, FALSE), c(NA_integer_, NA_integer_), k = 3)
  expect_equal(g$n, 7); expect_equal(g$step[1], 1 / 6)
})

test_that("the auto warm start works on a coarse grid that carries the model", {
  # The cold solves below are cut short by max_iter, so the warm start runs.
  # With one common step (the largest range / 6) its coarse grid could not carry
  # a non-singular design in any of the three cases, and the call stopped with
  # "Could not find a non-singular starting design".

  # (a) one covariate, k = 9 parameters (7 coarse points were too few): the
  #     warm start now reaches the optimum, which the cold solve does not in
  #     20 iterations (it needs about 30; the warm start about 10 per stage)
  im9  <- function(x) tcrossprod(legendre_vec(x[1], 9))
  cold <- suppressWarnings(optimal_design(design_box = list(c(-1, 1)), step_sequence = 0.01,
                                          info_matrix = im9, p = 1, max_iter = 20,
                                          auto_warm_start = FALSE))
  warm <- suppressWarnings(optimal_design(design_box = list(c(-1, 1)), step_sequence = 0.01,
                                          info_matrix = im9, p = 1, max_iter = 20))
  expect_true(warm$converged)
  expect_lte(warm$max_d, 1e-6)
  if (!cold$converged) expect_lt(warm$criterion, cold$criterion)

  # (b) two covariates whose ranges differ by a factor of 20 (the shorter one
  #     had a single level on the coarse grid)
  quad2 <- function(x) tcrossprod(c(1, x[1] / 20, (x[1] / 20)^2, x[2]))
  r <- suppressWarnings(optimal_design(design_box = list(c(0, 20), c(0, 1)),
                                       step_sequence = list(c(1, 0.05)),
                                       info_matrix = quad2, p = 0, max_iter = 1))
  expect_true(is.finite(r$criterion))
  expect_lt(abs(sum(r$weights) - 1), 1e-8)

  # (c) a covariate on [0, 1] next to a factor with 10 levels (the factor's
  #     level range set the step, which left the covariate two levels)
  fac10 <- function(x) tcrossprod(c(1, x[1], x[1]^2,
                                    as.numeric(seq_len(9) == x[2]) - (x[2] == 10)))
  r <- suppressWarnings(optimal_design(design_box = list(c(0, 1), 10), step_sequence = 0.05,
                                       info_matrix = fac10, p = 0, max_iter = 1))
  expect_true(is.finite(r$criterion))
  expect_lt(abs(sum(r$weights) - 1), 1e-8)
})

test_that("a warm-start grid too large to build is skipped and the cold solve returned", {
  # 12 candidate columns: 7 levels each would be 7^12 grid points
  set.seed(42)
  Xc  <- matrix(runif(60 * 12, -1, 1), 60, 12)
  lin <- function(x) tcrossprod(c(1, x))
  expect_warning(
    r <- optimal_design(candidate_set = Xc, info_matrix = lin, p = 0, max_iter = 1),
    "did NOT converge")
  cold <- suppressWarnings(optimal_design(candidate_set = Xc, info_matrix = lin, p = 0,
                                          max_iter = 1, auto_warm_start = FALSE))
  expect_false(r$converged)
  expect_equal(r$criterion, cold$criterion)
  expect_equal(ncol(r$support), 12L)
})

# ---- starting designs: the non-singularity test and the search ---------------
test_that("the starting-design test does not depend on the scale of the model", {
  ns <- OWEAdesign:::.nonsingular_info
  x  <- seq(-1, 1, length.out = 11)
  M  <- crossprod(outer(x, 0:9, "^")) / 11        # degree 9, monomial basis, 11 points
  expect_lt(det(M), 1e-20)                        # an absolute determinant test rejects it
  expect_true(ns(M))
  # neither the units of the covariate nor the scale of the parameters matter
  s <- 10^seq(-8, 8, length.out = 10)
  expect_true(ns(M * tcrossprod(s)))
  # a singular matrix (5 points, 10 parameters) is rejected at any scale
  S <- crossprod(outer(x[1:5], 0:9, "^")) / 5
  expect_false(ns(S))
  expect_false(ns(S * tcrossprod(s)))
  expect_false(ns(matrix(0, 3, 3)))
  expect_false(ns(diag(c(1, 0, 1))))
  expect_false(ns(matrix(NA_real_, 2, 2)))
})

test_that("well-posed but badly scaled models get a starting design", {
  # Both models stopped with "Could not find a non-singular starting design":
  # the determinant of EVERY design is below the absolute threshold 1e-20.
  # (a) polynomial regression of degree 9 in the monomial basis
  mono10 <- function(x) tcrossprod(x[1]^(0:9))
  leg10  <- function(x) tcrossprod(legendre_vec(x[1], 10))
  rm <- suppressWarnings(optimal_design(design_box = list(c(-1, 1)), step_sequence = 0.01,
                                        info_matrix = mono10, p = 0))
  rl <- suppressWarnings(optimal_design(design_box = list(c(-1, 1)), step_sequence = 0.01,
                                        info_matrix = leg10, p = 0))
  # (the monomial basis is ill-conditioned: certified to within 0.01% is enough)
  expect_true(rm$converged || rm$efficiency_lower_bound > 1 - 1e-4)
  expect_true(rl$converged)
  # the same model in an orthogonal basis has the same D-optimal design: the
  # D-efficiency of one design relative to the other, both in the Legendre basis
  det_leg <- function(r) {
    Fm <- t(vapply(r$support[, 1], legendre_vec, numeric(10), k = 10))
    det(crossprod(Fm * sqrt(r$weights)))
  }
  expect_lt(abs((det_leg(rm) / det_leg(rl))^(1 / 10) - 1), 1e-4)

  # (b) quadratic regression with the covariate in small units: on [0, 1e-4]
  #     the design is the one on [0, 1], rescaled
  quad <- function(x) tcrossprod(c(1, x[1], x[1]^2))
  r <- suppressWarnings(optimal_design(design_box = list(c(0, 1e-4)), step_sequence = 1e-6,
                                       info_matrix = quad, p = 0))
  expect_true(r$converged)
  expect_equal(sort(r$support[, 1]) * 1e4, c(0, 0.5, 1), tolerance = 1e-8)
  expect_equal(as.numeric(r$weights), rep(1 / 3, 3), tolerance = 1e-6)
})

test_that("a starting design is found whenever the candidate set carries one", {
  # 9 polynomial terms in x1 and a linear term in x2 (k = 10) on a 10 x 10
  # lattice.  The lattice carries the model, but the equally spaced start has
  # two levels of x1, and the 50 random draws of k + 1 points that followed all
  # missed for these seeds (15 of the seeds 1..200).
  fv   <- function(x) c(legendre_vec(x[1], 9), x[2])
  ax   <- seq(-1, 1, length.out = 10)
  X    <- as.matrix(expand.grid(ax, ax))
  info <- apply(X, 1, function(x) as.numeric(tcrossprod(fv(x))))      # k^2 x n
  z    <- matrix(0, 10, 10)
  for (seed in c(30, 74, 86)) {
    set.seed(seed)
    idx <- OWEAdesign:::.initial_support_idx(X, 1L, info, 10L, z, "auto")
    M   <- OWEAdesign:::.info_ind_R(idx, rep(1 / length(idx), length(idx)), 1L, info, 10L)
    expect_true(OWEAdesign:::.nonsingular_info(M))
  }
  # the start built by construction: at most k points, in matrix and vector mode
  # (the lattice is symmetric, so the two modes may break ties differently)
  g1 <- OWEAdesign:::.greedy_support_idx(1L, info, 10L, z)
  g0 <- OWEAdesign:::.greedy_support_idx(0L, apply(X, 1, fv), 10L, z)
  for (g in list(g1, g0)) {
    expect_equal(g$rank, 10L)
    expect_true(length(g$idx) >= 1L && length(g$idx) <= 10L)
    M <- OWEAdesign:::.info_ind_R(g$idx, rep(1 / length(g$idx), length(g$idx)), 1L, info, 10L)
    expect_true(OWEAdesign:::.nonsingular_info(M))
  }
  # an existing design that covers x1 leaves one direction to add
  M0 <- matrix(rowMeans(info), 10, 10); M0[10, ] <- 0; M0[, 10] <- 0
  expect_length(OWEAdesign:::.greedy_support_idx(1L, info, 10L, M0)$idx, 1L)

  # a candidate set that cannot carry the model: the error says why
  ax4   <- seq(-1, 1, length.out = 4)
  X4    <- as.matrix(expand.grid(ax4, ax4))
  info4 <- apply(X4, 1, function(x) as.numeric(tcrossprod(fv(x))))
  g4    <- OWEAdesign:::.greedy_support_idx(1L, info4, 10L, z)
  expect_length(g4$idx, 0L)
  expect_equal(g4$rank, 5L)                       # 4 levels of x1, and x2
  expect_error(OWEAdesign:::.initial_support_idx(X4, 1L, info4, 10L, z, "auto"),
               "16 candidate points together give an information matrix of rank 5")
})

test_that("start grids get the levels the model needs, not only k + 1 points", {
  # same model: k + 1 = 11 points are reached with 4 levels per covariate, but
  # the 9 terms in x1 need 9 levels
  fv  <- function(x) c(legendre_vec(x[1], 9), x[2])
  im  <- function(x) tcrossprod(fv(x))
  box <- list(c(-1, 1), c(-1, 1))
  lattice <- function(L) { a <- seq(-1, 1, length.out = L); as.matrix(expand.grid(a, a)) }
  infoX   <- function(X) apply(X, 1, function(x) as.numeric(im(x)))
  sg <- OWEAdesign:::.start_grid_search(4L, 11L, 1e5, function(L) L^2, lattice, infoX,
                                        1L, 10L, matrix(0, 10, 10))
  expect_true(sg$ok)
  expect_equal(sg$levels, 9L)
  expect_equal(nrow(sg$X), 81L)
  # no grid within the limits carries the model: the first grid, flagged
  sg <- OWEAdesign:::.start_grid_search(4L, 6L, 1e5, function(L) L^2, lattice, infoX,
                                        1L, 10L, matrix(0, 10, 10))
  expect_false(sg$ok)
  expect_equal(sg$levels, 4L)
  # a grid that one more level would not enlarge is not built again
  built <- 0L
  sg <- OWEAdesign:::.start_grid_search(4L, 20L, 1e5, function(L) 16,
                                        function(L) { built <<- built + 1L; lattice(4L) },
                                        infoX, 1L, 10L, matrix(0, 10, 10))
  expect_false(sg$ok)
  expect_equal(built, 1L)

  # the continuous search: an error with info_matrix, a useless result with
  # info_vector (max_d of order 1e12) before
  set.seed(1)
  rm <- suppressWarnings(optimal_design(design_box = box, continuous = TRUE, p = 0,
                                        info_matrix = im, n_audit = 0))
  set.seed(1)
  rv <- suppressWarnings(optimal_design(design_box = box, continuous = TRUE, p = 0,
                                        info_vector = function(x) fv(x), n_audit = 0))
  # (the continuous search may certify to within 0.01% rather than to eps0)
  expect_true(rm$converged || rm$efficiency_lower_bound > 1 - 1e-4)
  expect_true(rv$converged || rv$efficiency_lower_bound > 1 - 1e-4)
  expect_equal(rm$criterion, rv$criterion, tolerance = 1e-4)

  # the auto warm start: its 7 x 7 coarse grid cannot carry the model either.
  # The cold solve needs about 30 iterations, the warm start about 15 per stage.
  cold <- suppressWarnings(optimal_design(design_box = box, step_sequence = 0.05, p = 0,
                                          info_matrix = im, max_iter = 25,
                                          auto_warm_start = FALSE))
  warm <- suppressWarnings(optimal_design(design_box = box, step_sequence = 0.05, p = 0,
                                          info_matrix = im, max_iter = 25))
  expect_true(warm$converged)
  if (!cold$converged) expect_lt(warm$criterion, cold$criterion)
})
