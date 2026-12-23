# Fractions moving over a year at a season's rates

The annual movement fractions a CTMC prior is placed on, which are a
year at the season's rates, or, for a season split into steps, a year
through its steps in order, each for its share.

## Usage

``` r
ctmc_year_fractions(Q, len = 1)
```

## Arguments

- Q:

  The rates of the season's steps, row convention (as `Mrate` is stored)
  `[region from x region to x step]`; a season not split into steps is
  one step, its rates a matrix.

- len:

  Each step's share of the year (default = `1`, the season is one step).

## Value

The annual fractions, row convention `[region from x region to]`.
