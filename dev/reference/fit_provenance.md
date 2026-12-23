# Get the SPoRC version and commit used for a fit

The commit comes from the GitHub install, or from the local git
repository under
[`devtools::load_all`](https://devtools.r-lib.org/reference/load_all.html).
It is `NA` for any other install.

## Usage

``` r
fit_provenance()
```

## Value

Named list: `package_version`, `commit_sha`, `commit_source`
(`"github"`, `"local_git"` or `"unknown"`), `r_version`, `rtmb_version`
and `fit_time`.
