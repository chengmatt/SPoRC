# Predict fishery input sample sizes from fishing mortality

Predicts a year's fishery input sample size from its F. For each region,
sex and fleet, the input sample size is interpolated between the
smallest and largest positive values in years `1:(y - 1)`, by the ratio
of \\F_y\\ to the largest past \\F\\ (capped at 1). The mean past value
is used when the largest past \\F\\ is zero, and zero when there are no
past values.

## Usage

``` r
predict_sim_fish_iss_fmort(ISS_FishComps, Fmort, y, seas, sim)
```

## Arguments

- ISS_FishComps:

  Fishery input sample sizes
  `[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`.

- Fmort:

  Fishing mortality
  `[n_regions x n_yrs x n_seas x n_fish_fleets x n_sims]`.

- y:

  Year index to predict.

- seas:

  Season index.

- sim:

  Replicate index.

## Value

Input sample sizes `[n_regions x y x 1 x n_sexes x n_fish_fleets]`, with
past values in years `1:(y - 1)` and the prediction in year `y`.
