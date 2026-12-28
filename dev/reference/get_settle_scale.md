# Scale recruits up to the start of the season they settle in

Recruits that settle partway through a season enter the numbers at age
at its start. They are scaled up by the natural mortality between the
start of the season and settlement, so natural mortality alone brings
them back to the number that settle.

## Usage

``` r
get_settle_scale(natmort_rec, seasdur, rec_settle_frac)
```

## Arguments

- natmort_rec:

  Natural mortality of the first age in the season, rate per year.

- seasdur:

  Duration of the season, fraction of a year.

- rec_settle_frac:

  Fraction of the season elapsed at settlement. `NULL` is the start of
  the season.

## Value

The scalar on the recruits, with the length of `natmort_rec`, or `1`
when `rec_settle_frac` is `NULL`.
