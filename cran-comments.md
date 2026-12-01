# CRAN submission comments - pgplsim 0.1.0

## First submission

This is the first CRAN submission of pgplsim.

The package implements penalized generalized partially linear
single-index models for Gaussian, binomial, and Poisson outcomes.

## Test environments

The package was checked using R-hub on:

- Linux, R-devel
- Windows, R-devel
- macOS Intel, R-devel
- macOS ARM64, R-devel
- Ubuntu Linux, R-release (R 4.6.2)
- Ubuntu Linux, R-devel (Clang)

An additional Clang AddressSanitizer (ASAN) check was conducted.

## R-hub check results

All seven original R-hub checks completed with:

- 0 ERRORs
- 0 WARNINGs

Five checks completed without NOTEs. Two Ubuntu container
environments (ubuntu-clang and ubuntu-release) produced a
NOTE concerning CPU time relative to elapsed time during
unit testing.

## Investigation of CPU-time NOTEs

The original checks on ubuntu-clang and ubuntu-release
reported CPU-to-elapsed-time ratios of approximately 3.7
during unit testing.

Follow-up diagnostic checks were conducted on both affected
platforms with numerical-library threading restricted to
one thread through environment variables.

Both diagnostic checks completed with:

- 0 ERRORs
- 0 WARNINGs
- 0 NOTEs

The CPU-to-elapsed-time ratios decreased to approximately
1.0 on both platforms.

These results suggest that the original NOTEs were associated
with numerical-library multithreading in the check environments.

No package source code, statistical algorithms, package
dependencies, or unit tests were modified for the diagnostic
checks. The thread restrictions were applied only to the
GitHub Actions workflow.

## Unit test results

All seven original R-hub checks and both follow-up
diagnostic checks reported:

- 403 passing expectations
- 0 failures
- 0 warnings
- 1 intentional CRAN-specific test skip

The skipped test concerns parallel bootstrap execution.

The test suite covers Gaussian, binomial, and Poisson
model fitting, prediction, covariance estimation,
smoothing parameter estimation, bootstrap inference,
and Poisson offset handling.

## Local Windows check

The final source tarball was checked using
R CMD check --as-cran on Windows 11 x64 with R 4.4.0.

The initial check reported:

- 0 ERRORs
- 0 WARNINGs
- 3 NOTEs

One NOTE concerned Pandoc availability. This was resolved
by making the existing RStudio-provided Pandoc installation
(version 3.6.3) accessible through the system PATH.

The follow-up check of the same source tarball reported:

- 0 ERRORs
- 0 WARNINGs
- 2 NOTEs

The remaining NOTEs were:

    checking CRAN incoming feasibility ... NOTE
    New submission

and

    checking for future file timestamps ... NOTE
    unable to verify current time

The first NOTE is expected for an initial CRAN submission.
The second appears to be related to local environment time
verification and did not occur in the standard R-hub checks.

The final local unit test results were:

- 403 passing expectations
- 0 failures
- 0 warnings
- 1 intentional CRAN-specific test skip

Unit testing required approximately 12.7 seconds of
elapsed time, with a CPU-to-elapsed-time ratio of 0.952.
No additional numerical-library thread restrictions
were applied during the local Windows check.

All examples, vignette rebuilding checks, and PDF and HTML
reference manual checks completed successfully.

No package source code, documentation, dependencies, or
unit tests were modified between the initial and follow-up
checks.

## Package functionality

The package supports:

- Gaussian models with an identity link
- Binomial models with a logit link
- Poisson models with a log link

It provides model fitting, prediction, analytical covariance
estimation, and bootstrap inference.

## Additional information

- Package version: 0.1.0
- Minimum R version: 4.4.0
- License: MIT
- No reverse dependencies are known.

## Final Win-builder verification

The frozen source tarball prepared for CRAN submission was
additionally checked using Win-builder under R-devel on
December 1, 2026.

Test environment:

- Windows Server 2022 x64
- R-devel (unstable), 2026-11-17, r90926
- GCC 14.3.0

The check completed with:

- 0 ERRORs
- 0 WARNINGs
- 1 NOTE

The only NOTE was:

    checking CRAN incoming feasibility ... NOTE
    New submission

This NOTE is expected for an initial CRAN submission.

Package installation, examples, unit tests, vignette
rebuilding, and PDF and HTML reference manual checks
all completed successfully.

The unit-test results were:

- 403 passing expectations
- 0 failures
- 0 warnings
- 1 intentional CRAN-specific test skip

Unit testing required 11.17 seconds of elapsed time,
with a CPU-to-elapsed-time ratio of approximately 0.999.

These results are consistent with the previous local
and cross-platform validation results. Neither the
previously observed CPU-time NOTEs nor the local
time-verification NOTE occurred in this check.
