## Submission

This is a new package.

## Test environments

- macOS (local), R 4.5.3: `R CMD check --as-cran`
- GitHub Actions (macOS, Windows, Ubuntu; R release, devel and oldrel-1): to be run before submission

## R CMD check results

0 errors | 0 warnings | 1 note

- The note is that of a new submission.

## Notes

- The tests of the gradients need the suggested package RTMB and are skipped without it.
- `rtdists` (>= 0.12-0) is needed for its racing diffusion functions.
