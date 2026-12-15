# Draw recruitment from an inverse Gaussian distribution

Draws recruitment from an inverse Gaussian distribution whose parameters
come from the arithmetic and harmonic means of a recruitment series
(method of moments). Used under `recruitment_opt = "inv_gauss"` in
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).

## Usage

``` r
rinvgauss_rec(sims, recruitment)
```

## Arguments

- sims:

  Number of draws.

- recruitment:

  Recruitment series, all positive.

## Value

Numeric vector of `sims` recruitment draws.
