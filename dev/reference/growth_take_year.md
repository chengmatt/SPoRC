# Copy one year of growth output into the model arrays

Under cohort growth, a year's keys, lengths, weights and growth
parameters are only known once the population dynamics reach that year,
so they are copied into the model arrays one year at a time.

## Usage

``` r
growth_take_year(dest, growth, y, derive_waa)
```

## Arguments

- dest:

  Named list of the model's growth arrays.

- growth:

  Growth output, from
  [`Get_Growth_Year`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth_Year.md).

- y:

  Year index to copy.

- derive_waa:

  Whether the weight at age arrays are present (`0` or `1`).

## Value

`dest` with year `y` filled.
