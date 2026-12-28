# Read dsem arrow and lag notation

Reads arrow lines into the paths, sds and covariances of a dynamic
structural equation model (dsem), one arrow per line. The notation is
that of the `dsem` package (Thorson et al. 2024).

## Usage

``` r
read_dsem_arrows(
  dsem_arrows,
  variables,
  covs = NULL,
  mod_var_logscale = FALSE,
  variance = "conditional"
)
```

## Arguments

- dsem_arrows:

  Arrow lines, as a character vector with one arrow per element or a
  string with one arrow per line (required). `#` starts a comment.

- variables:

  Names of the series the arrows may use (required).

- covs:

  Groups of series whose innovations may covary, each group one string
  such as `"a, b"` (default = `NULL`). A covariance is added for every
  pair in a group.

- mod_var_logscale:

  Whether a moderated sd or covariance is the exponential of its
  moderating series (default = `FALSE`, natural scale).

- variance:

  What an sd line means (default = `"conditional"`). Options:

  - `"conditional"`: The innovation sd, so the spread of a series also
    includes what its paths add, \\s / \sqrt{1 - \rho^2}\\ under a self
    path \\\rho\\

  - `"diagonal"`: The marginal sd of the series, with the innovation sd
    solved each year as if the innovations were independent

  - `"marginal"`: The marginal sd of the series, keeping the innovation
    correlations from the covariance lines, so every cell lands on its
    sd line exactly

  The two marginal forms only differ with covariance lines, and are the
  `constant_variance` settings of the `dsem` package. They need
  stationary paths, and cannot be used with an sd of zero or a moderated
  sd.

## Value

A list with:

- `arrows`:

  Data frame with one row per arrow: `type`, `from`, `to`, `lag`,
  `name`, `start`, `par`, `from_idx`, `to_idx` and `mod_idx`

- `variables`:

  Series names

- `beta_names`:

  Names of the estimated paths and covariances, natural scale

- `ln_sd_names`:

  Names of the estimated sds, log scale

- `mod_var_logscale`:

  As given

- `series_order`:

  Order the series can be drawn in within a year, `NULL` when same-year
  paths form a loop

- `project_k`:

  Whether each series has its sd fixed at zero

- `variance`:

  As given

## Details

Each line takes one of three forms:

- `"from -> to, lag, name, start"`: A path, where series `from` in year
  `t - lag` affects series `to` in year `t`

- `"a <-> a, 0, name, start"`: The innovation sd of series `a`

- `"a <-> b, 0, name, start"`: A covariance between the innovations of
  `a` and `b`

A name of `NA` fixes the arrow at `start`, a name used on several arrows
is one shared parameter, and a name that is a series makes the arrow
moderated by that series. A series with no sd line is given an estimated
one. Note that a negative lag reads `from` in a later year, so it is
meant for axes that are not time, such as ages or length bins.

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

Thorson, J. T. dsem: Dynamic structural equation models. R package.
<https://james-thorson-noaa.github.io/dsem/>
