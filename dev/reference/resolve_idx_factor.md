# Factor sd and loading for one simulated index cell

A cell inside the covariance gets its own sd and loading. A cell outside
it (a projection year, or a cell the fleet was not fit to) gets the mean
sd and loading, so the series can be drawn past the end of the data.

## Usage

``` r
resolve_idx_factor(mvn, r, y, seas)
```

## Arguments

- mvn:

  One fleet's element from
  [`build_idx_factor`](https://chengmatt.github.io/SPoRC/dev/reference/build_idx_factor.md).

- r, y, seas:

  Region, year and season indices.

## Value

List with `d`, `lambda`, and `row`, the cell's row in the covariance
(`NA` outside it).
