# ===========================================================================
# grid.R -- candidate-grid construction and neighbourhood refinement.
# ===========================================================================

# Number of grid steps of size `by` that fit in [lo, hi]: the grid of a
# covariate is lo, lo + by, ..., lo + n * by with n = .grid_steps(lo, hi, by),
# the largest number of steps that stays inside the range.  Every grid, every
# grid size and every lattice index in the package uses this one rule.  (The
# count used before, round((hi - lo) / by), put the last point OUTSIDE the range
# when the step does not divide it and the remainder is half a step or more:
# step 0.6 on [0, 1] gave the grid 0, 0.6, 1.2.)  .grid_slack() absorbs the
# rounding error of the quotient (hi - lo) / by for a step that does divide the
# range (0.6 / 0.01 is 59.99999999999999): the ends and the step are decimal
# numbers stored in binary, so the quotient is off by up to a few units of
# eps * (|lo| + |hi|) / by.
.grid_slack <- function(lo, hi, by)
  1e-9 + 8 * .Machine$double.eps * (abs(lo) + abs(hi)) / by
.grid_steps <- function(lo, hi, by) floor((hi - lo) / by + .grid_slack(lo, hi, by))

# Warn when a grid step does not divide the range of its covariate: the grid
# then ends before the upper end, which is often a support point of an optimal
# design.  `by` is the per-covariate step, with factor covariates already set to
# range (levels - 1) and step 1.
#
# One call of a design function builds several grids from the same step (the
# reference solves of a compound design, the whole-box check, the candidate set
# of an exact design).  Such a function opens a scope with
#     .step_scope_begin(); on.exit(.step_scope_end(), add = TRUE)
# and within the outermost scope a given warning is issued once.  Outside any
# scope (make_grid() or candidate_grid() called directly) it is always issued.
.step_state <- new.env(parent = emptyenv())
.step_state$depth <- 0L
.step_state$seen  <- character(0)
.step_scope_begin <- function() {
  if (.step_state$depth <= 0L) { .step_state$depth <- 0L; .step_state$seen <- character(0) }
  .step_state$depth <- .step_state$depth + 1L
  invisible(NULL)
}
.step_scope_end <- function() {
  .step_state$depth <- max(.step_state$depth - 1L, 0L)
  invisible(NULL)
}

.warn_step_remainder <- function(lower, upper, by) {
  rem <- (upper - lower) / by - .grid_steps(lower, upper, by)   # fraction of a step left
  bad <- which(is.finite(rem) & rem > .grid_slack(lower, upper, by))
  if (!length(bad)) return(invisible(NULL))
  last <- lower[bad] + .grid_steps(lower[bad], upper[bad], by[bad]) * by[bad]
  fmt  <- function(z) vapply(z, function(u) format(u, digits = 7), character(1))
  msg  <- sprintf(paste0(
    "the grid step does not divide the range of %s: %s. The grid ends at the ",
    "last point inside the range, so the upper end is not a grid point; choose ",
    "a step that divides the range to have both ends in the grid."),
    if (length(bad) == 1L) sprintf("covariate %d", bad)
    else paste("covariates", paste(bad, collapse = ", ")),
    paste(sprintf("step %s on [%s, %s] ends at %s", fmt(by[bad]), fmt(lower[bad]),
                  fmt(upper[bad]), fmt(last)), collapse = "; "))
  if (.step_state$depth > 0L) {
    if (msg %in% .step_state$seen) return(invisible(NULL))
    .step_state$seen <- c(.step_state$seen, msg)
  }
  warning(msg, call. = FALSE)
  invisible(NULL)
}

#' Build a full rectangular candidate grid.
#'
#' Reconciles the two calling conventions of the original packages: it accepts
#' \code{lower}/\code{upper} corners (information-vector version) and uses the
#' robust point count of the information-matrix version.
#'
#' The grid of a covariate starts at its lower end and takes steps of size
#' \code{by} for as long as it stays inside the range, so no grid point lies
#' outside \code{[lower, upper]}. If the step does not divide the range, the
#' grid ends before the upper end, which is then not a grid point, and a
#' warning says so; choose a step that divides the range to have both ends in
#' the grid.
#'
#' @param lower,upper numeric vectors: the range of each covariate.
#' @param by grid step: a scalar (same step for every covariate) or a vector
#'   with one step per covariate.
#' @return an \eqn{N \times d} matrix, one row per grid point, the first
#'   dimension varying fastest.
#' @export
make_grid <- function(lower, upper, by) {
  d <- length(lower)
  if (length(upper) != d)
    stop("'lower' and 'upper' must have the same length", call. = FALSE)
  if (length(by) == 1L) by <- rep(by, d)
  if (length(by) != d)
    stop("'by' must have length 1 or length(lower)", call. = FALSE)
  if (any(!is.finite(by)) || any(by <= 0))
    stop("'by' must be finite and positive", call. = FALSE)
  if (any(upper < lower))
    stop("'upper' must not be below 'lower'", call. = FALSE)
  .warn_step_remainder(lower, upper, by)
  axes <- lapply(seq_len(d), function(j) {
    lower[j] + (0:.grid_steps(lower[j], upper[j], by[j])) * by[j]
  })
  X <- as.matrix(expand.grid(axes))
  colnames(X) <- if (!is.null(names(lower))) names(lower)
                 else paste0("x", seq_len(d))
  rownames(X) <- NULL
  X
}

#' Discretize a design box into a fixed candidate set.
#'
#' Handles both CONTINUOUS and FACTOR (categorical) covariates, using the same
#' \code{design_box} convention as \code{\link{optimal_design}}: an entry
#' \code{c(lo, hi)} is a continuous covariate discretized by \code{step}, while a
#' single integer \code{L >= 2} is a factor whose levels \code{1..L} are always
#' enumerated in full (factors are not affected by \code{step}).
#'
#' @param design_box list with one entry per covariate: a \code{c(lo, hi)} pair
#'   (continuous) or a single integer \code{L >= 2} (a factor with levels
#'   \code{1..L}). For example \code{list(c(2), c(3), c(0, 6))} is two factors
#'   (2 and 3 levels) and one continuous covariate on \code{[0, 6]}.
#' @param step grid spacing for the CONTINUOUS covariates: a scalar (same
#'   spacing for every continuous covariate), a vector with one entry per
#'   continuous covariate, or a vector with one entry per covariate (factor
#'   entries are ignored). Factor covariates always enumerate all their levels.
#'   The grid of a covariate starts at \code{lo} and never leaves the range, so
#'   a step should divide the range: if it does not, \code{hi} is not a grid
#'   point (a warning says so).
#' @return an \eqn{n \times N} numeric matrix of all grid points; factor columns
#'   hold integer levels \code{1..L}.
#' @export
candidate_grid <- function(design_box, step) {
  meta      <- .parse_design_box(design_box)
  is_factor <- meta$is_factor
  by        <- .expand_stage_step(as.numeric(step), is_factor,
                                  sum(!is_factor), length(design_box))
  unname(.factor_make_grid(meta$lo, meta$hi, by, is_factor, meta$nlevels))
}

# Expand one stage's step specification into a full length-N per-covariate `by`
# vector.  `s` may be a scalar (same step for every continuous covariate), a
# vector of length n_continuous, or a vector of length N (one per covariate,
# factor entries ignored).  Factor dims get a placeholder step of 1 (their axes
# always enumerate all levels downstream).
.expand_stage_step <- function(s, is_factor, ncont, N) {
  s  <- as.numeric(s)
  by <- numeric(N)
  if (length(s) == 1L) {
    by[!is_factor] <- s
  } else if (length(s) == ncont) {
    by[!is_factor] <- s
  } else if (length(s) == N) {
    by[!is_factor] <- s[!is_factor]
  } else {
    stop(sprintf(paste0("each grid step must be a scalar, or have length %d ",
                        "(continuous covariates) or %d (all covariates)."),
                 ncont, N), call. = FALSE)
  }
  if (any(!is_factor & (!is.finite(by) | by <= 0)))
    stop("continuous grid steps must be finite and positive.", call. = FALSE)
  by[is_factor] <- 1
  by
}

# Normalize a user step_sequence into a list of per-covariate `by` vectors, one
# per refinement stage (coarsest first).  `step_sequence` may be:
#   * a numeric vector -- each element is one stage's scalar step, applied to
#     every continuous covariate (the classic uniform-step form);
#   * a list           -- each element is one stage's per-covariate steps, a
#     numeric vector of length 1, n_continuous, or N (see .expand_stage_step);
#   * a matrix         -- one row per stage, columns as for the list form.
# Returns a list of length-N numeric `by` vectors (factor entries set to 1).
.normalize_step_sequence <- function(step_sequence, is_factor) {
  N     <- length(is_factor)
  ncont <- sum(!is_factor)
  stages <-
    if (is.list(step_sequence))        step_sequence
    else if (is.matrix(step_sequence)) lapply(seq_len(nrow(step_sequence)),
                                              function(i) step_sequence[i, ])
    else                               as.list(as.numeric(step_sequence))
  lapply(stages, function(s) .expand_stage_step(s, is_factor, ncont, N))
}

# Internal: factor-aware full grid.  Continuous dims are stepped by `by`; factor
# dims (is_factor[j] TRUE) always enumerate their levels 1..nlevels[j].  When
# there are no factors this is exactly make_grid(lower, upper, by).
.factor_make_grid <- function(lower, upper, by, is_factor = NULL, nlevels = NULL) {
  d <- length(lower)
  if (is.null(is_factor) || !any(is_factor)) return(make_grid(lower, upper, by))
  if (length(by) == 1L) by <- rep(by, d)
  lo <- lower; hi <- upper; byv <- by
  for (j in which(is_factor)) { lo[j] <- 1; hi[j] <- nlevels[j]; byv[j] <- 1 }
  make_grid(lo, hi, byv)        # factor dims yield exactly 1..nlevels[j]
}

# Internal: infinity-norm distance from each row of `pts` to its nearest point
# of the FULL design_box + step grid, without building or scanning the grid.
# The grid is a Cartesian product of per-covariate axes, so the nearest grid
# point is the coordinate-wise nearest axis value: continuous dim j has axis
# lo[j] + k*by[j], k = 0...grid_steps(lo[j], hi[j], by[j]) (as in make_grid);
# factor dims enumerate 1..nlevels[j].  O(m*d) instead of O(m*N*d).
.offgrid_dmax <- function(pts, lo, hi, by, is_factor, nlevels) {
  pts <- as.matrix(pts)
  dev <- matrix(0, nrow(pts), ncol(pts))
  for (j in seq_len(ncol(pts))) {
    ax_lo <- if (is_factor[j]) 1 else lo[j]
    b     <- if (is_factor[j]) 1 else by[j]
    kmax  <- if (is_factor[j]) nlevels[j] - 1 else .grid_steps(lo[j], hi[j], b)
    k <- pmin(pmax(round((pts[, j] - ax_lo) / b), 0), kmax)
    dev[, j] <- abs(pts[, j] - (ax_lo + k * b))
  }
  apply(dev, 1, max)
}

# Internal: factor-aware refined grid.  Continuous dims use the same
# neighbourhood-refinement logic as refined_grid(); factor dims always enumerate
# ALL their levels at every stage (categorical dims are not refined).  Delegates
# to refined_grid() when there are no factors.
.factor_refined_grid <- function(box_lo, box_hi, prev_support, neighbor_radius,
                                 new_step, is_factor = NULL, nlevels = NULL) {
  if (is.null(is_factor) || !any(is_factor))
    return(refined_grid(box_lo, box_hi, prev_support, neighbor_radius, new_step))
  N    <- length(box_lo)
  if (length(new_step) == 1L)        new_step        <- rep(new_step, N)
  if (length(neighbor_radius) == 1L) neighbor_radius <- rep(neighbor_radius, N)
  Nmax <- .grid_steps(box_lo, box_hi, new_step)          # last lattice index inside the box
  prev_support <- as.matrix(prev_support)
  pieces <- list()
  for (s in seq_len(nrow(prev_support))) {
    x <- prev_support[s, ]
    axes <- lapply(seq_len(N), function(d) {
      if (is_factor[d]) return(seq_len(nlevels[d]))      # all levels, every stage
      jc  <- (x[d] - box_lo[d]) / new_step[d]
      jlo <- max(0,       ceiling(jc - neighbor_radius[d] / new_step[d]))
      jhi <- min(Nmax[d], floor(  jc + neighbor_radius[d] / new_step[d]))
      if (jlo <= jhi) box_lo[d] + (jlo:jhi) * new_step[d] else numeric(0)
    })
    if (all(lengths(axes) > 0))
      pieces[[length(pieces) + 1L]] <- unname(as.matrix(expand.grid(axes)))
    snap <- numeric(N)
    for (d in seq_len(N))
      snap[d] <- if (is_factor[d]) min(max(round(x[d]), 1L), nlevels[d])
                 else box_lo[d] + min(max(round((x[d] - box_lo[d]) / new_step[d]), 0),
                                      Nmax[d]) * new_step[d]
    pieces[[length(pieces) + 1L]] <- matrix(snap, nrow = 1L)
  }
  unique(do.call(rbind, pieces))
}

# Internal: refined grid for one stage of appro_opt_seq() (information-vector
# convention).  Keeps the by_cur-spaced lattice points lying within
# +/- 2 * by_prev of any current support point, clipped to [lower, upper].
.refine_grid <- function(centers, by_prev, by_cur, lower, upper) {
  d    <- ncol(centers)
  Mmax <- floor((upper - lower) / by_cur + 1e-9)
  idx  <- vector("list", nrow(centers))
  for (i in seq_len(nrow(centers))) {
    cc <- as.numeric(centers[i, ])
    axes <- lapply(seq_len(d), function(j) {
      m_lo <- ceiling((cc[j] - 2 * by_prev[j] - lower[j]) / by_cur[j] - 1e-9)
      m_hi <- floor  ((cc[j] + 2 * by_prev[j] - lower[j]) / by_cur[j] + 1e-9)
      m_lo <- max(0, m_lo)
      m_hi <- min(Mmax[j], m_hi)
      if (m_hi < m_lo) {
        mm <- round((cc[j] - lower[j]) / by_cur[j])
        min(max(mm, 0), Mmax[j])
      } else m_lo:m_hi
    })
    idx[[i]] <- as.matrix(expand.grid(axes))
  }
  idx <- unique(do.call(rbind, idx))
  X <- sweep(sweep(idx, 2, by_cur, `*`), 2, lower, `+`)
  colnames(X) <- colnames(centers)
  rownames(X) <- NULL
  X
}

# Internal: refined grid for one stage of optimal_design() (information-matrix
# convention).  All points on the global step-`new_step` grid within an
# infinity-radius `neighbor_radius` of some point in `prev_support`, clipped to
# the box, plus the snapped previous support so a warm start is representable.
refined_grid <- function(box_lo, box_hi, prev_support, neighbor_radius, new_step) {
  N    <- length(box_lo)
  if (length(new_step) == 1L)        new_step        <- rep(new_step, N)
  if (length(neighbor_radius) == 1L) neighbor_radius <- rep(neighbor_radius, N)
  Nmax <- .grid_steps(box_lo, box_hi, new_step)          # last lattice index inside the box
  pieces <- list()
  prev_support <- as.matrix(prev_support)
  for (s in seq_len(nrow(prev_support))) {
    x <- prev_support[s, ]
    axes <- lapply(seq_len(N), function(d) {
      jc  <- (x[d] - box_lo[d]) / new_step[d]
      jlo <- max(0,       ceiling(jc - neighbor_radius[d] / new_step[d]))
      jhi <- min(Nmax[d], floor(  jc + neighbor_radius[d] / new_step[d]))
      if (jlo <= jhi) box_lo[d] + (jlo:jhi) * new_step[d] else numeric(0)
    })
    if (all(lengths(axes) > 0))
      pieces[[length(pieces) + 1L]] <- unname(as.matrix(expand.grid(axes)))
    # the previous support snapped to the lattice, kept inside the box
    snap <- box_lo + pmin(pmax(round((x - box_lo) / new_step), 0), Nmax) * new_step
    pieces[[length(pieces) + 1L]] <- matrix(snap, nrow = 1L)
  }
  unique(do.call(rbind, pieces))
}
