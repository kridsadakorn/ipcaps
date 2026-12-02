## Resubmission

This is a resubmission of IPCAPS, which was archived on 2025-07-10 because check issues were not corrected.
The reported issues are fixed:

* `inst/CITATION` now uses `bibentry()` and `c(person())` (no `citEntry()`, `personList()` or `middle`).
* The unused packages `Matrix` and `expm` were removed from Imports.

## Test environments

* GitHub Actions (`--as-cran`): macOS (R 4.6.2), Windows (R 4.6.2, R-devel 4.7.0), Ubuntu (R-devel 4.7.0, R 4.6.2, R 4.5.3)
* win-builder: R-devel (fill in after the 1.1.16 run)

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission / Package was archived on CRAN. Expected for a resubmission.

## Reverse dependencies

None on CRAN.
