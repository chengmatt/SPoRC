# Selectivity deviation map by region and fleet

Builds the map used by
[`Get_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md)
to divide a shared deviation's penalty between the regions and fleets
that share it, so a deviation shared across fleets (`"est_shared_f_x"`)
is penalized once, as one shared across regions is.

## Usage

``` r
sel_devs_by_unit(map, cont_tv, pe_wt)
```

## Arguments

- map:

  Deviation map `[n_regions x n_yrs x n_bins x n_sexes x n_fleets]`.

- cont_tv:

  Time variation code `[n_regions x n_fleets]`.

- pe_wt:

  Penalty weight of each fleet. A fleet with a weight of zero is not
  penalized.

## Value

An array `[(n_regions * n_fleets) x n_yrs x n_bins x n_sexes x 1]`,
where unit `r + (f - 1) * n_regions` is region `r` and fleet `f`, with
`NA` where a unit is not penalized.
