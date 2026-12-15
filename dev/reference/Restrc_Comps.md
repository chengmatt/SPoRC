# Restructure composition values

Helper function used within
[`get_comp_prop`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md).
Normalizes the observed and expected compositions for one year, season
and fleet by composition type, as the likelihood fits them, and applies
ageing error to expected age compositions.

## Usage

``` r
Restrc_Comps(Exp, Obs, Comp_Type, age_or_len, AgeingError)
```

## Arguments

- Exp:

  Expected compositions
  `[n_regions x 1 x 1 x n_model_bins x n_sexes x 1]` (one year, season
  and fleet).

- Obs:

  Observed compositions
  `[n_regions x 1 x 1 x n_obs_bins x n_sexes x 1]`.

- Comp_Type:

  Integer composition type. Options:

  - `"agg"` (`0`): Aggregated across regions and sexes

  - `"spltRspltS"` (`1`): Split by region and sex (no implicit sex ratio
    information)

  - `"spltRjntS"` (`2`): Split by region, joint by sex (implicit sex
    ratio information)

- age_or_len:

  Indicator for age (`0`) or length (`1`) compositions.

- AgeingError:

  Ageing error matrix `[n_model_ages x n_obs_ages]`, applied to age
  compositions only.

## Value

A list with `Exp` and `Obs`, each `[n_regions x n_obs_bins x n_sexes]`.
