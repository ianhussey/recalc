## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* "Possibly misspelled words in DESCRIPTION: Heathers, Nuijten, al, et".
  These are the cited authors' names and "et al.".

## Notes

* This is the first CRAN submission of this package.
* 'strait' (in Suggests) is the author's companion package. It is used
  conditionally, via `requireNamespace()`, in one check
  (`recalc_missing_subgroup()` with `scale_min`/`scale_max`). recalc will be
  submitted only after 'strait' is on CRAN.
* Some domain terms flagged by the spell checker are intentional and are
  listed in `inst/WORDLIST` (e.g. "recalculate", "multiverse", "Welch",
  "disattenuation").
* The package contains no compiled code and writes only to `tempdir()`.
* `run_app()` starts the bundled 'Shiny' apps (in `inst/apps/`), so its
  example runs only in interactive sessions; 'shiny' and the apps' other
  packages are in Suggests.

## Test environments

* local macOS Tahoe 26.6 (aarch64), R 4.5.2: `devtools::check(remote = TRUE,
  manual = TRUE)` (2026-12-14, recalc 0.8.5), 0 errors, 0 warnings, 1 NOTE.
  While 'strait' is not on CRAN, the NOTE also lists the `Remotes` field and
  'strait' as a Suggests not in mainstream repositories; the `Remotes` field
  is removed before submission.
* GitHub Actions: macOS and Windows (release), Ubuntu (release, oldrel-1)
* win-builder (Windows Server 2022), R-release 4.6.2 (recalc 0.8.7): the
  NOTE above, plus, while 'strait' is not on CRAN, `Remotes`, "Suggests not
  in mainstream repositories: strait" and "Unknown package 'strait' in Rd
  xrefs". These go away once 'strait' is on CRAN and `Remotes` is removed.
* win-builder, R-devel: result pending
