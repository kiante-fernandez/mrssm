## Submission

This is a new package.

## Test environments

- macOS (local), R 4.5.3: `R CMD check --as-cran`
- GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1), and Ubuntu (release) without the suggested package RTMB
- win-builder: Windows, R-devel (2026-12-09 r91045 ucrt)

## R CMD check results

0 errors | 0 warnings | 1 note

- New submission.
- Possibly misspelled words in DESCRIPTION: Heathcote, Zandt. These are author names in the references (Brown & Heathcote, 2008; Tillman, Van Zandt & Logan, 2020).

## Notes

- The tests of the gradients need the suggested package RTMB and are skipped without it.
- `rtdists` (>= 0.12-0) is needed for its LBA functions.
