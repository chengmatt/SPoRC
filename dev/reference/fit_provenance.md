# Record which SPoRC build produced a fit

Reads the package version and, for an install from GitHub (through
remotes or pak), the commit it was built from. Under
[`devtools::load_all`](https://devtools.r-lib.org/reference/load_all.html)
from a git checkout, the commit is that checkout's current commit, and a
plain local install gives `NA`. A saved fit then shows which code made
it.

## Usage

``` r
fit_provenance()
```

## Value

Named list: `package_version`, `commit_sha` (40 character hash or `NA`),
`commit_source` (`"github"`, `"local_git"` or `"unknown"`), `r_version`,
`rtmb_version` and `fit_time`.
