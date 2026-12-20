## OWEAdesign 0.6.1 (update of a package on CRAN)

This is a bug-fix release. OWEAdesign 0.6.0 was published on 2026-12-09, so
the update comes early; the reason is that both bugs affect the result for
valid input (details in NEWS.md).

1. A grid step that does not divide the range of its covariate could give
   design points OUTSIDE the design region (step 0.6 on [0, 1] gave the grid
   0, 0.6, 1.2). A grid now never leaves the range, and a warning says when
   the step leaves the upper end out of the grid.

2. For some models and design regions that are perfectly valid,
   `optimal_design()` stopped with "Could not find a non-singular starting
   design after 50 tries". Four causes of that error are fixed:

   * the coarse grid of the automatic warm start could be too coarse for the
     model (one covariate and 8 or more parameters; covariates with very
     different ranges; a covariate next to a factor with many levels);
   * the test for a non-singular starting design was an absolute one on the
     determinant, so a well-posed but badly scaled model could not be started;
   * the search for a starting design ended in random draws and could miss on
     a grid that does carry the model;
   * start grids were sized by their number of points only, which is not
     enough when one of several covariates carries many model terms.

There is no change to the user interface: no function, argument or return
value was added, removed or renamed. Tests were added for every fix. One
existing test of the compound-design solver asked for a sensitivity below
1e-8 where the solver's tolerance is 1e-6; GitHub's current Ubuntu runners
return 1.5e-8 there (the square root of the machine epsilon), so the test now
uses the solver's tolerance.

### Test environments

* GitHub Actions, `R CMD check --as-cran`: R-devel, R-release and R-oldrel on
  Ubuntu; R-release on macOS and on Windows
  (https://github.com/minyangstat-eng/OWEAdesign/actions)
* Windows 11, R 4.3.2 (local): `R CMD check --as-cran`

### R CMD check results

0 errors | 0 warnings | 0 notes

(The local check shows two notes that come from the local machine, not from
the package: it cannot verify the current time, and pandoc is not installed
to check README.md / NEWS.md.)

### CRAN checks of 0.6.0

All 12 flavors report OK; there is nothing to correct there.

### Reverse dependencies

There are none.
