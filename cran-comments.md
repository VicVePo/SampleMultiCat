## Submission

This is the first submission of SampleMultiCat to CRAN.

## Test environments

* Local: Windows 11 x64, R 4.6.1 — `R CMD check --as-cran --no-manual`
* GitHub Actions (configured in `.github/workflows/R-CMD-check.yaml`; update
  this list with the results of the first run before submitting):
  macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission.

## Notes for the reviewer

* The package writes to the console only through its `print()` methods.
* The Spanish text in the output (`language = "es"`) is deliberately written
  without accented characters so that all R sources are ASCII.
* `pmsampsize` is listed in Suggests and is used only in tests, conditionally
  (`skip_if_not_installed()`), to cross-check numerical results.

## Downstream dependencies

None (new package).
