# Grids never leave the design region.  A grid step that does not divide the
# range of its covariate used to put the last grid point OUTSIDE the range
# (step 0.6 on [0, 1] gave 0, 0.6, 1.2); now the grid ends inside the range and
# a warning says that the upper end is not a grid point.

inside <- function(x, lo, hi) all(x >= lo - 1e-12 & x <= hi + 1e-12)

# number of "step does not divide the range" warnings of a call (all warnings
# are muffled, so the count does not depend on what else the call reports)
step_warnings <- function(expr) {
  n <- 0L
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("does not divide the range", conditionMessage(w))) n <<- n + 1L
    invokeRestart("muffleWarning")
  })
  n
}

lin  <- function(x) c(1, x[1])
quad <- function(x) c(1, x[1], x[1]^2)

test_that("the number of grid steps is the number that fits in the range", {
  gs <- OWEAdesign:::.grid_steps
  expect_equal(gs(0, 1, 0.6), 1)             # 0, 0.6: 1.2 is outside
  expect_equal(gs(0, 1, 0.3), 3)
  expect_equal(gs(0, 1, 0.35), 2)
  # steps that divide the range, also when the quotient falls just below an
  # integer in floating point (0.6 / 0.01 = 59.99999999999999)
  expect_equal(gs(0, 1, 0.1), 10)
  expect_equal(gs(0, 0.6, 0.01), 60)
  expect_equal(gs(-1, 1, 1e-4), 20000)
  expect_equal(gs(0, 3, 0.05), 60)
  expect_equal(gs(0, 1, 1e-7), 1e7)          # also on a very fine grid
  expect_equal(gs(0, 123.4, 1e-5), 12340000)
  # ... and when the ends are large next to the step: the quotient is then off
  # by more ((37.290593 - 35.45) / 1e-6 = 1840592.9999999984)
  expect_equal(gs(35.45, 37.290593, 1e-6), 1840593)
  expect_equal(gs(-49.83, -47.912787, 1e-6), 1917213)
  expect_equal(gs(37.123, 38.623, 1e-6), 1500000)
  # a step that does not divide the range is not taken for one that does
  expect_equal(gs(37.123, 38.6234, 1e-3), 1500)
  expect_equal(gs(2, 2, 0.5), 0)             # zero range: a single point
  expect_equal(gs(c(0, -2), c(1, 2), c(0.25, 0.4)), c(4, 10))
})

test_that("make_grid() and candidate_grid() stay inside the range", {
  expect_warning(g <- make_grid(0, 1, 0.6), "does not divide the range of covariate 1")
  expect_equal(as.numeric(g), c(0, 0.6))
  expect_warning(g <- make_grid(c(0, 0), c(1, 2), c(0.5, 0.75)), "covariate 2")
  expect_equal(sort(unique(g[, 2])), c(0, 0.75, 1.5))
  expect_warning(g <- candidate_grid(list(c(0, 1), 3), 0.6), "does not divide the range")
  expect_equal(nrow(g), 6L)
  expect_true(inside(g[, 1], 0, 1))

  # a step that divides the range: both ends, no warning, the grid as before
  expect_silent(g <- make_grid(c(-1, 0), c(1, 0.6), c(0.5, 0.01)))
  expect_equal(nrow(g), 5L * 61L)
  expect_equal(range(g[, 1]), c(-1, 1))
  expect_equal(range(g[, 2]), c(0, 0.6))
  expect_equal(make_grid(0, 1, 0.25)[, 1], c(0, 0.25, 0.5, 0.75, 1))

  expect_error(make_grid(0, 1, 0), "positive")
  expect_error(make_grid(1, 0, 0.1), "below")
})

test_that("designs stay inside the design region when a step does not divide the range", {
  box <- list(c(0, 1))
  # one stage (the support was {0, 1.2}), with the whole-box check
  r <- suppressWarnings(optimal_design(design_box = box, step_sequence = 0.6, info_vector = lin,
                                       p = 0, check_global = TRUE))
  expect_equal(sort(as.numeric(r$support)), c(0, 0.6))
  expect_true(r$converged)
  # two stages: the lattice of the second step, 0.35, reached 1.05
  r <- suppressWarnings(optimal_design(design_box = box, step_sequence = c(0.5, 0.35),
                                       info_vector = quad, p = 0))
  expect_true(inside(r$support, 0, 1))
  # the refinement lattice itself, and the previous support snapped onto it
  expect_true(inside(OWEAdesign:::refined_grid(0, 1, matrix(1, 1, 1), 0.5, 0.35), 0, 1))
  expect_true(inside(OWEAdesign:::refined_grid(0, 1, matrix(1, 1, 1), 0.05, 0.35), 0, 1))
  g <- OWEAdesign:::.factor_refined_grid(c(0, 1), c(1, 3), matrix(c(1, 2), 1, 2), c(0.5, 1),
                                         c(0.35, 1), c(FALSE, TRUE), c(NA, 3L))
  expect_true(inside(g[, 1], 0, 1))
  expect_setequal(g[, 2], 1:3)

  # exact design (the support was {0, 1.2})
  r <- suppressWarnings(exact_design(n = 6, design_box = box, step_sequence = 0.6,
                                     info_vector = lin, p = 0))
  expect_true(inside(r$support, 0, 1))

  # compound design: step 0.7 on [-2, 2] reached 2.2
  f1 <- function(x, th) { q <- c(1, x[1]); e <- sum(q * th)
                          (exp(e / 2) / (1 + exp(e))) * q }
  f2 <- function(x, th) { q <- c(1, x[1], x[1]^2); e <- sum(q * th)
                          (exp(e / 2) / (1 + exp(e))) * q }
  cmp <- list(list(info_vector = f1, theta = c(0.5, 1), p = 0),
              list(info_vector = f2, theta = c(0.5, 1, -0.5), p = 0))
  r <- suppressWarnings(compound_design(cmp, design_box = list(c(-2, 2)), step_sequence = 0.7))
  expect_true(inside(r$support, -2, 2))

  # verify_optimality(): {0, 0.6} is D-optimal on the grid of step 0.6; the
  # check grid used to contain 1.2 and reported a violation there
  v <- suppressWarnings(verify_optimality(support = matrix(c(0, 0.6), ncol = 1),
                                          weights = c(0.5, 0.5), design_box = box, step = 0.6,
                                          info_vector = lin, p = 0))
  expect_lte(v$max_sensitivity, 1e-8)
  expect_true(inside(v$maximiser, 0, 1))
})

test_that("the app's grid helpers use the same rule", {
  spec <- list(design_box = list(x = c(0, 1)), finest = 0.6, continuous = FALSE)
  set.seed(1)
  s <- OWEAdesign:::.ui_srs_design(spec, 200)             # the random comparison design
  expect_true(inside(s$support, 0, 1))
  expect_equal(s$pool_size, 2)
  expect_equal(OWEAdesign:::.ui_verify_points(spec), 2)
  expect_equal(OWEAdesign:::.ui_verify_points(spec, step = 0.6), 2)
  expect_equal(OWEAdesign:::.ui_verify_points(spec, step = 0.25), 5)
  # the default step of a grid check after a continuous search divides the
  # range (a fortieth rounded to two digits gave 0.12 for a range of 5)
  cs <- list(design_box = list(x = c(0, 5), z = c(-1, 6)), finest = numeric(0),
             continuous = TRUE)
  st <- as.numeric(strsplit(OWEAdesign:::.ui_verify_step_default(cs), ", ")[[1]])
  expect_equal(st, c(5, 7) / 40)
  expect_equal(OWEAdesign:::.grid_steps(c(0, -1), c(5, 6), st), c(40, 40))
})

test_that("the warning about a step that does not divide the range comes once per call", {
  box <- list(c(0, 1))
  expect_equal(step_warnings(optimal_design(design_box = box, step_sequence = 0.6,
                                            info_vector = lin, p = 0)), 1L)
  # the whole-box check builds the same grid again
  expect_equal(step_warnings(optimal_design(design_box = box, step_sequence = 0.6,
                                            info_vector = lin, p = 0, check_global = TRUE)), 1L)
  # an exact design builds its candidate set after the approximate design
  expect_equal(step_warnings(exact_design(n = 6, design_box = box, step_sequence = 0.6,
                                          info_vector = lin, p = 0)), 1L)
  # steps that divide the range: no warning
  expect_equal(step_warnings(optimal_design(design_box = box, step_sequence = c(0.5, 0.25),
                                            info_vector = lin, p = 0)), 0L)
  # called directly, make_grid() warns every time
  expect_equal(step_warnings({ make_grid(0, 1, 0.6); make_grid(0, 1, 0.6) }), 2L)
  # a call that stops with an error leaves no scope open
  try(optimal_design(design_box = box, step_sequence = 0.6, p = 0,
                     info_vector = function(x) stop("no model")), silent = TRUE)
  expect_equal(OWEAdesign:::.step_state$depth, 0L)
  expect_equal(step_warnings(optimal_design(design_box = box, step_sequence = 0.6,
                                            info_vector = lin, p = 0)), 1L)
})
