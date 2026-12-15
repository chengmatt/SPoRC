# Map fishing mortality parameters

Builds the maps for `ln_F_devs`
`[n_regions x n_years x n_seas x n_fish_fleets]` and `ln_F_mean`
`[n_regions x n_seas x n_fish_fleets]`. Fishing mortality is estimated
where catch or catch at age is used, or where the catch observation is
missing (`NA`) rather than zero. `ln_F_mean` is estimated when a region,
season and fleet is fished in at least one year.

## Usage

``` r
do_Fmort_mapping(input_list)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

## Value

Updated `input_list` with `$map$ln_F_devs` and `$map$ln_F_mean`.
