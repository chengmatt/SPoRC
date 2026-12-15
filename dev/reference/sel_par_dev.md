# A selectivity parameter in one year

Returns the parameter times `exp(dev)`, or the parameter plus `dev` when
the deviations for that parameter are added on the natural scale.

## Usage

``` r
sel_par_dev(value, dev, additive)
```

## Arguments

- value:

  Parameter on the natural scale (e.g., the age at 50% selection).

- dev:

  Deviation for that year.

- additive:

  Whether the deviation is added (`TRUE`) or multiplied as `exp(dev)`
  (`FALSE`).

## Value

The parameter value in that year.
