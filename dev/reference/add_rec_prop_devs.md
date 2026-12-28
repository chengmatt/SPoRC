# Put one year's deviations on proportions of recruitment

Used for the proportions by season and by population. Each proportion is
multiplied by \\\exp(\epsilon)\\, with no deviation for the first, and
the products are divided by their sum. A proportion of zero stays at
zero.

## Usage

``` r
add_rec_prop_devs(prop, devs)
```

## Arguments

- prop:

  Proportions before the deviations, which sum to one.

- devs:

  Deviations of the year, for every proportion after the first.

## Value

Proportions of the year, with the length of `prop`.
