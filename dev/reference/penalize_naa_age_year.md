# Penalty on one age by year innovation surface

The age and year part of
[`Get_NAA_state_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/Get_NAA_state_penalty.md)
for one population, region and sex, applied after any correlation across
regions has been accounted for.

## Usage

``` r
penalize_naa_age_year(eps_ya, sd_prs, NAA_re, pe, ny, na)
```

## Arguments

- eps_ya:

  Innovations `[year x age]`, decorrelated across regions when a region
  correlation is used.

- sd_prs:

  Standard deviation for this population, region and sex.

- NAA_re:

  Structure over ages and years, as in
  [`Get_NAA_state_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/Get_NAA_state_penalty.md).

- pe:

  Correlation parameters by age, year and cohort, unconstrained.

- ny, na:

  Number of years and ages where the state is turned on.

## Value

Negative log likelihood (scalar).
