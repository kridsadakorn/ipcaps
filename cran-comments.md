## Resubmission

This is a resubmission of IPCAPS, which was archived on 2025-07-10 because check issues were not corrected.
The reported issues are fixed in 1.1.11:

* `inst/CITATION` now uses `bibentry()` and `c(person())` (no `citEntry()`, `personList()` or `middle`).
* The unused packages `Matrix` and `expm` were removed from Imports.

## Test environments

* GitHub Actions: macOS (release), Windows (release, devel), Ubuntu (devel, release, oldrel-1)
* win-builder: R-devel
* (fill in results before submitting)

## R CMD check results

0 errors | 0 warnings | 1 note

* "New submission / Package was archived on CRAN" (expected for a resubmission).

## Reverse dependencies

None on CRAN.
