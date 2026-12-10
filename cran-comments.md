## Submission

This is a new package.

## Test environments

- macOS (local), R 4.5.3: `R CMD check --as-cran`
- GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1), and Ubuntu (release) without the suggested package RTMB

## R CMD check results

0 errors | 0 warnings | 1 note

- New submission.

## Notes

- The tests of the gradients need the suggested package RTMB and are skipped without it.
- `rtdists` (>= 0.12-0) is needed for its racing diffusion functions.
