## Resubmission of OWEAdesign 0.6.0 (new package)

This is a resubmission. It addresses the two points raised in the latest
CRAN reply:

* Package and software names in the Description field are single-quoted and
  written with their exact case: 'C++', 'RcppArmadillo' and 'shiny' (the
  last one was previously written 'Shiny').
* No example uses `\dontrun{}` any more. The four examples that were wrapped
  (`compound_design()`, `compound_criterion()`, `compound_exact_design()`
  and `fit_design()`) each run in under one second, so they were unwrapped
  and are now executed by `R CMD check`.

The points of the earlier reply remain fixed (quoted software names; no
relative file URIs in README.md).

### Test environments

* Windows 11, R 4.3.2 (local): `R CMD check --as-cran`
* GitHub Actions (R-devel, R-release and R-oldrel on Ubuntu; R-release on
  macOS and Windows): https://github.com/minyangstat-eng/OWEAdesign/actions

### R CMD check results

0 errors | 0 warnings | 1 note

* "New submission": this is the package's first submission.

### Comments for the CRAN team

* The package implements the Optimal Weights Exchange Algorithm of Yang,
  Biedermann and Tang (2013) <doi:10.1080/01621459.2013.806268> for general
  linear, nonlinear and generalized linear models. It is unrelated to the
  existing CRAN package OWEA (crossover designs), apart from the shared
  algorithm name; that is why this package is called OWEAdesign.
* The compiled code is C++ via Rcpp / RcppArmadillo; no system requirements
  beyond a C++ compiler.
* The slower tests (a few Shiny server tests and the alternative solver's
  tests) are skipped on CRAN with `skip_on_cran()`; the remaining tests run
  in well under a minute.
