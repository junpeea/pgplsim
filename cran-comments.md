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

Windows 11 x64, R 4.4.0:

- 0 ERRORs
- 0 WARNINGs
- 1 NOTE

The NOTE was:

    checking for future file timestamps ... unable to verify current time

This NOTE appears to be related to local environment time
verification. It did not occur in the standard R-hub checks.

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
