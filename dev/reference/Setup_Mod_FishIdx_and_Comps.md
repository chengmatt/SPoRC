# Set up fishery indices and composition data

Sets up the observed fishery indices, retained and discard age and
length compositions, and conditional age-at-length data, for both the
pooled and population-specific data sources, with their likelihoods,
overdispersion parameters and mapping. Input sample sizes left as `NULL`
are summed from the observed compositions each year. Call after
[`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md).

## Usage

``` r
Setup_Mod_FishIdx_and_Comps(
  input_list,
  ObsFishIdx,
  ObsFishIdx_SE,
  sigmaFishIdx_spec = "fix",
  sigmaFishIdx_map = NULL,
  sigmaFishIdx_pop_spec = "fix",
  sigmaFishIdx_pop_map = NULL,
  ObsFishIdx_pop = NULL,
  ObsFishIdx_pop_SE = NULL,
  UseFishIdx_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  fish_idx_type,
  FishLenComps_sel = rep("age", input_list$data$n_fish_fleets),
  fish_waa_selected = rep(0, input_list$data$n_fish_fleets),
  UseFishIdx,
  ObsFishAgeComps,
  UseFishAgeComps,
  ISS_FishAgeComps = NULL,
  ObsFishLenComps,
  UseFishLenComps,
  ISS_FishLenComps = NULL,
  FishAgeComps_LikeType,
  FishLenComps_LikeType,
  FishAgeComps_Type,
  FishLenComps_Type,
  ObsFishAgeComps_pop = NULL,
  UseFishAgeComps_pop = array(0, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ISS_FishAgeComps_pop = NULL,
  ObsFishLenComps_pop = NULL,
  UseFishLenComps_pop = array(0, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ISS_FishLenComps_pop = NULL,
  FishAgeComps_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
  FishLenComps_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
  FishAgeComps_pop_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_fish_fleets, sep = ""),
  FishLenComps_pop_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_fish_fleets, sep = ""),
  fish_idx_ages = NULL,
  FishAgeComps_bins = NULL,
  FishLenComps_bins = NULL,
  Fish_caal_bins = NULL,
  FishAgeComps_pop_bins = NULL,
  FishLenComps_pop_bins = NULL,
  FishIdx_LikeType = rep("lognormal", input_list$data$n_fish_fleets),
  FishIdx_seas_Type = NULL,
  FishIdx_pop_seas_Type = NULL,
  FishAgeComps_seas_Type = NULL,
  FishAgeComps_pop_seas_Type = NULL,
  FishLenComps_seas_Type = NULL,
  FishLenComps_pop_seas_Type = NULL,
  FishAgeComps_discard_seas_Type = NULL,
  FishAgeComps_discard_pop_seas_Type = NULL,
  FishLenComps_discard_seas_Type = NULL,
  FishLenComps_discard_pop_seas_Type = NULL,
  FishIdx_Cov = NULL,
  FishIdx_Corr = NULL,
  ObsFish_caal = NULL,
  UseFish_caal = NULL,
  ISS_Fish_caal = NULL,
  Fish_caal_LikeType = rep("none", input_list$data$n_fish_fleets),
  Fish_caal_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets,
    sep = ""),
  ObsFishAgeComps_discard = array(0, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, length(input_list$data$ages),
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  UseFishAgeComps_discard = array(0, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ISS_FishAgeComps_discard = NULL,
  ObsFishLenComps_discard = array(0, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, obs_len_bins(input_list),
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  UseFishLenComps_discard = array(0, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ISS_FishLenComps_discard = NULL,
  FishAgeComps_discard_LikeType = rep("none", input_list$data$n_fish_fleets),
  FishLenComps_discard_LikeType = rep("none", input_list$data$n_fish_fleets),
  FishAgeComps_discard_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_fish_fleets, sep = ""),
  FishLenComps_discard_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_fish_fleets, sep = ""),
  ObsFishAgeComps_discard_pop = NULL,
  UseFishAgeComps_discard_pop = array(0, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ISS_FishAgeComps_discard_pop = NULL,
  ObsFishLenComps_discard_pop = NULL,
  UseFishLenComps_discard_pop = array(0, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ISS_FishLenComps_discard_pop = NULL,
  FishAgeComps_discard_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
  FishLenComps_discard_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
  FishAgeComps_discard_pop_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_fish_fleets, sep = ""),
  FishLenComps_discard_pop_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_fish_fleets, sep = ""),
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- ObsFishIdx:

  Observed fishery index
  `[n_regions x n_years x n_seas x n_fish_fleets]` (required).

- ObsFishIdx_SE:

  Standard errors for `ObsFishIdx`, with the same dimensions (required),
  on the log scale for a lognormal index.

- sigmaFishIdx_spec:

  How the fishery index observation error is estimated, one value per
  fleet (default = `"fix"`). Options:

  - `"fix"` (`0`): Reported standard errors used as given

  - `"est_additive"` (`1`): An estimated component added to the reported
    standard errors

  - `"est_quadrature"` (`2`): An estimated component added in quadrature

  - `"est_replace"` (`3`): An estimated value in place of the reported
    standard errors

  An estimated component is confounded with a likelihood weight (see
  [`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)),
  and cannot be used with a multivariate normal index.

- sigmaFishIdx_map:

  Groups of fleets that share one `ln_sigmaFishIdx` parameter, length
  `n_fish_fleets`, where fleets with the same value share a parameter
  and `NA` is fixed at its starting value (default = `NULL`, one
  parameter per fleet).

- sigmaFishIdx_pop_spec:

  How the population-specific fishery index observation error is
  estimated, with the same options as `sigmaFishIdx_spec` (default =
  `"fix"`).

- sigmaFishIdx_pop_map:

  Groups of fleets that share one `ln_sigmaFishIdx_pop` parameter, as in
  `sigmaFishIdx_map` (default = `NULL`, one parameter per fleet).

- ObsFishIdx_pop:

  Observed population-specific fishery index
  `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]` (default =
  `NULL`).

- ObsFishIdx_pop_SE:

  Standard errors for `ObsFishIdx_pop`, with the same dimensions
  (default = `NULL`).

- UseFishIdx_pop:

  Indicator for whether to fit each population-specific index
  observation `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = all `0`).

- fish_idx_type:

  Index units for each fleet (required). Options:

  - `"abd"` (`0`): Abundance

  - `"biom"` (`1`): Biomass

  - `"none"` (`999`): No index

  The index is computed from the mean numbers available over the season,
  \\N (1 - e^{-Z}) / Z\\, times the fleet's selectivity and retention,
  so there is no timing within the season to set.

- FishLenComps_sel:

  Whether length-based selectivity is applied at age or at length, for
  each fleet (default = `"age"` for every fleet). Options:

  - `"age"` (`0`): Selectivity applied at age, then fish are spread over
    lengths

  - `"length"` (`1`): Fish spread over lengths first, then selectivity
    applied at length, so the longer fish of an age are selected more
    often

  Requires length-based fishery selectivity, and uses the fleet's own
  age-length key at mid season.

- fish_waa_selected:

  Indicator for whether the fleet's catch biomass uses the mean weight
  of the fish it catches at each age, \\\sum_l P(l \mid a) s(l) w(l) /
  \sum_l P(l \mid a) s(l)\\, rather than the population mean weight, for
  each fleet (default = `0` for every fleet). Requires weight at age
  from a growth model and length-based fishery selectivity. With
  length-based retention, \\s(l)\\ is multiplied by the share retained
  at each length for the landed fish, and by the share thrown back for
  the discarded fish. Under `0`, landed and discarded fish of an age
  weigh the same.

- UseFishIdx:

  Indicator for whether to fit each index observation
  `[n_regions x n_years x n_seas x n_fish_fleets]` (required).

- ObsFishAgeComps:

  Observed fishery age compositions
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (required), as counts or proportions (with proportions, supply
  `ISS_FishAgeComps`). Ages are the observed ages of the ageing error
  matrix.

- UseFishAgeComps:

  Indicator for whether to fit each age composition
  `[n_regions x n_years x n_seas x n_fish_fleets]` (required).

- ISS_FishAgeComps:

  Input sample sizes for the age compositions
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  `NULL`, summed from `ObsFishAgeComps` following the composition type).

- ObsFishLenComps:

  Observed fishery length compositions
  `[n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]`
  (required), where the length bins are the model's, or the columns of
  `LenBinMap` when given. Only checked when `fit_lengths = 1`.

- UseFishLenComps:

  Indicator for whether to fit each length composition
  `[n_regions x n_years x n_seas x n_fish_fleets]` (required).

- ISS_FishLenComps:

  Input sample sizes for the length compositions
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  `NULL`, summed from `ObsFishLenComps` following the composition type).

- FishAgeComps_LikeType:

  Likelihood for the age compositions, one value per fleet (required).
  Options:

  - `"none"` (`999`): Not fit

  - `"Multinomial"` (`0`): Multinomial

  - `"Dirichlet-Multinomial"` (`1`): Dirichlet-multinomial

  - `"iid-Logistic-Normal"` (`2`): Logistic normal, iid

  - `"1d-Logistic-Normal"` (`3`): Logistic normal, AR1 across bins

  - `"2d-Logistic-Normal"` (`4`): Logistic normal, AR1 across bins and
    correlated across sexes

  - `"iid-Logistic-Normal-miss0"` (`5`), `"1d-Logistic-Normal-miss0"`
    (`6`), `"2d-Logistic-Normal-miss0"` (`7`): The logistic normal forms
    with empty bins dropped

  The `miss0` forms drop empty bins (rather than adding `addtocomp`) and
  divide their sd by the square root of the input sample size, and
  one-step-ahead residuals are not available for them. The 2d forms need
  compositions joint across sexes (`"spltRjntS"`).

- FishLenComps_LikeType:

  Likelihood for the length compositions, with the same options as
  `FishAgeComps_LikeType` (required).

- FishAgeComps_Type:

  Age composition type by year and fleet, given as
  `"<type>_Year_x-y_Fleet_f"`, where `x` and `y` are year indices and
  `y` may be `"terminal"` (required). Options:

  - `"agg"`: Aggregated across regions and sexes

  - `"spltRspltS"`: Split by region and sex

  - `"spltRjntS"`: Split by region, joint across sexes

  - `"none"`: Not fit

  For example,
  `c("spltRjntS_Year_1-10_Fleet_1", "agg_Year_11-terminal_Fleet_1")`.
  Every year of every fleet must be covered.

- FishLenComps_Type:

  Length composition type by year and fleet, in the same form as
  `FishAgeComps_Type` (required).

- ObsFishAgeComps_pop:

  Observed population-specific fishery age compositions
  `[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`). Required when any `UseFishAgeComps_pop = 1`.

- UseFishAgeComps_pop:

  Indicator for whether to fit each population-specific age composition
  `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]` (default =
  all `0`).

- ISS_FishAgeComps_pop:

  Input sample sizes for the population-specific age compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = `NULL`, summed from `ObsFishAgeComps_pop`).

- ObsFishLenComps_pop:

  Observed population-specific fishery length compositions
  `[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]`
  (default = `NULL`). Required when `fit_lengths = 1` and any
  `UseFishLenComps_pop = 1`.

- UseFishLenComps_pop:

  Indicator for whether to fit each population-specific length
  composition `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = all `0`).

- ISS_FishLenComps_pop:

  Input sample sizes for the population-specific length compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = `NULL`, summed from `ObsFishLenComps_pop`).

- FishAgeComps_pop_LikeType:

  Likelihood for the population-specific age compositions, with the same
  options as `FishAgeComps_LikeType` (default = `"none"` for every
  fleet).

- FishLenComps_pop_LikeType:

  Likelihood for the population-specific length compositions, with the
  same options as `FishAgeComps_LikeType` (default = `"none"` for every
  fleet).

- FishAgeComps_pop_Type:

  Population-specific age composition type, in the same form as
  `FishAgeComps_Type` (default = `"none"` for every fleet and year).

- FishLenComps_pop_Type:

  Population-specific length composition type, in the same form as
  `FishAgeComps_Type` (default = `"none"` for every fleet and year).

- fish_idx_ages:

  Ages that contribute to each fleet's index, as a list with one element
  per fleet (age indices, or `NULL` for all ages) or an array
  `[n_ages x n_fish_fleets]` of 0/1 weights (default = `NULL`, all
  ages). The compositions are not affected.

- FishAgeComps_bins:

  Age bins each fleet's age compositions are fit over, as a list with
  one element per fleet (bin indices, or `NULL` for all bins) or an
  array `[n_obs_ages x n_fish_fleets]` of 0/1 weights (default = `NULL`,
  all bins). Bins are the observed ages, after any ageing error. The
  observed and expected compositions are both renormalized over the bins
  kept, and each fleet must keep at least two bins. For compositions
  joint across sexes, the bins are dropped from each sex, so the sex
  ratio is the ratio within the bins kept.

- FishLenComps_bins:

  Length bins each fleet's length compositions are fit over, as in
  `FishAgeComps_bins` (default = `NULL`, all bins). Bins are the
  observed length bins, after any `LenBinMap`.

- Fish_caal_bins:

  Age bins each fleet's conditional age-at-length data are fit over, as
  in `FishAgeComps_bins` and applied to every length bin (default =
  `NULL`, all bins).

- FishAgeComps_pop_bins:

  Age bins each fleet's population-specific age compositions are fit
  over, as in `FishAgeComps_bins` (default = `NULL`, all bins).

- FishLenComps_pop_bins:

  Length bins each fleet's population-specific length compositions are
  fit over, as in `FishLenComps_bins` (default = `NULL`, all bins).

- FishIdx_LikeType:

  Likelihood for each fleet's index (default = `"lognormal"` for every
  fleet). Options:

  - `"lognormal"` (`0`): Lognormal, with standard errors on the log
    scale

  - `"normal"` (`1`): Normal, on the arithmetic scale

  - `"mvn"` (`2`): Multivariate normal on the arithmetic scale, with a
    fixed covariance from `FishIdx_Cov`

  One-step-ahead residuals are only available for lognormal fleets. The
  population-specific index uses the same likelihood, except under
  `"mvn"`, where it stays lognormal.

- FishIdx_seas_Type:

  Whether the fishery index is fit by season or once a year in a
  seasonal model, one value for all fleets or one per fleet (default =
  `NULL`, `"spltSeas"` for every fleet). Options:

  - `"spltSeas"` (`0`): Fit in the season of the observation

  - `"aggSeas"` (`1`): Prediction summed over the seasons of the year
    and fit to one observation

  Under `"aggSeas"`, the observation sits in one season, and only that
  season can be turned on in each region and year of the matching `Use`
  array. The same options apply to the other `_seas_Type` arguments.

- FishIdx_pop_seas_Type:

  Whether the population-specific fishery index is fit by season or once
  a year, with the same options as `FishIdx_seas_Type` (default =
  `NULL`, `"spltSeas"`).

- FishAgeComps_seas_Type:

  Whether the fishery age compositions are fit by season or once a year,
  with the same options as `FishIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- FishAgeComps_pop_seas_Type:

  Whether the population-specific fishery age compositions are fit by
  season or once a year, with the same options as `FishIdx_seas_Type`
  (default = `NULL`, `"spltSeas"`).

- FishLenComps_seas_Type:

  Whether the fishery length compositions are fit by season or once a
  year, with the same options as `FishIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- FishLenComps_pop_seas_Type:

  Whether the population-specific fishery length compositions are fit by
  season or once a year, with the same options as `FishIdx_seas_Type`
  (default = `NULL`, `"spltSeas"`).

- FishAgeComps_discard_seas_Type:

  Whether the discard age compositions are fit by season or once a year,
  with the same options as `FishIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- FishAgeComps_discard_pop_seas_Type:

  Whether the population-specific discard age compositions are fit by
  season or once a year, with the same options as `FishIdx_seas_Type`
  (default = `NULL`, `"spltSeas"`).

- FishLenComps_discard_seas_Type:

  Whether the discard length compositions are fit by season or once a
  year, with the same options as `FishIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- FishLenComps_discard_pop_seas_Type:

  Whether the population-specific discard length compositions are fit by
  season or once a year, with the same options as `FishIdx_seas_Type`
  (default = `NULL`, `"spltSeas"`).

- FishIdx_Cov:

  Fixed covariance matrices for `"mvn"` fleets, as a list with one
  element per fleet (`NULL` for other fleets) (default = `NULL`). Each
  matrix is square, with one row per fitted observation, ordered as they
  appear in that fleet's `UseFishIdx` (region varying fastest, then
  year, then season).

- FishIdx_Corr:

  Correlation between any two index observations of each `"mvn"` fleet
  `[n_fish_fleets]`, from 0 to less than 1, and `NA` for fleets that use
  `FishIdx_Cov` (default = `NULL`). The covariance is built from this
  and `ObsFishIdx_SE`, on the arithmetic scale.

- ObsFish_caal:

  Observed conditional age-at-length
  `[n_regions x n_years x n_seas x n_caal_lens x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`, no CAAL data). Each length row is the age
  composition of the fish aged from that length bin.

- UseFish_caal:

  Indicator for whether to fit each length bin
  `[n_regions x n_years x n_seas x n_caal_lens x n_fish_fleets]`
  (default = `NULL`). Length bins with no aged fish are skipped.

- ISS_Fish_caal:

  Input sample sizes, the number of fish aged in each length bin
  `[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_fish_fleets]`
  (default = `NULL`, summed from `ObsFish_caal`).

- Fish_caal_LikeType:

  Likelihood for the conditional age-at-length data, one value per fleet
  (default = `"none"` for every fleet). Options:

  - `"none"` (`999`): Not fit

  - `"Multinomial"` (`0`): Multinomial

  - `"Dirichlet-Multinomial"` (`1`): Dirichlet-multinomial

  The logistic normal forms are not available, since each length bin's
  age sample is generally small with many zeros.

- Fish_caal_Type:

  Conditional age-at-length composition type, in the same form as
  `FishAgeComps_Type` (default = `"none"` for every fleet and year).

- ObsFishAgeComps_discard:

  Observed discard age compositions
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = all `0`).

- UseFishAgeComps_discard:

  Indicator for whether to fit each discard age composition
  `[n_regions x n_years x n_seas x n_fish_fleets]` (default = all `0`).

- ISS_FishAgeComps_discard:

  Input sample sizes for the discard age compositions
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  `NULL`, summed from `ObsFishAgeComps_discard`).

- ObsFishLenComps_discard:

  Observed discard length compositions
  `[n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]`
  (default = all `0`).

- UseFishLenComps_discard:

  Indicator for whether to fit each discard length composition
  `[n_regions x n_years x n_seas x n_fish_fleets]` (default = all `0`).

- ISS_FishLenComps_discard:

  Input sample sizes for the discard length compositions
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  `NULL`, summed from `ObsFishLenComps_discard`).

- FishAgeComps_discard_LikeType:

  Likelihood for the discard age compositions, with the same options as
  `FishAgeComps_LikeType` (default = `"none"` for every fleet).

- FishLenComps_discard_LikeType:

  Likelihood for the discard length compositions, with the same options
  as `FishAgeComps_LikeType` (default = `"none"` for every fleet).

- FishAgeComps_discard_Type:

  Discard age composition type, in the same form as `FishAgeComps_Type`
  (default = `"none"` for every fleet and year).

- FishLenComps_discard_Type:

  Discard length composition type, in the same form as
  `FishAgeComps_Type` (default = `"none"` for every fleet and year).

- ObsFishAgeComps_discard_pop:

  Observed population-specific discard age compositions
  `[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`).

- UseFishAgeComps_discard_pop:

  Indicator for whether to fit each population-specific discard age
  composition `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = all `0`).

- ISS_FishAgeComps_discard_pop:

  Input sample sizes for the population-specific discard age
  compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = `NULL`, summed from `ObsFishAgeComps_discard_pop`).

- ObsFishLenComps_discard_pop:

  Observed population-specific discard length compositions
  `[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]`
  (default = `NULL`).

- UseFishLenComps_discard_pop:

  Indicator for whether to fit each population-specific discard length
  composition `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = all `0`).

- ISS_FishLenComps_discard_pop:

  Input sample sizes for the population-specific discard length
  compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = `NULL`, summed from `ObsFishLenComps_discard_pop`).

- FishAgeComps_discard_pop_LikeType:

  Likelihood for the population-specific discard age compositions, with
  the same options as `FishAgeComps_LikeType` (default = `"none"` for
  every fleet).

- FishLenComps_discard_pop_LikeType:

  Likelihood for the population-specific discard length compositions,
  with the same options as `FishAgeComps_LikeType` (default = `"none"`
  for every fleet).

- FishAgeComps_discard_pop_Type:

  Population-specific discard age composition type, in the same form as
  `FishAgeComps_Type` (default = `"none"` for every fleet and year).

- FishLenComps_discard_pop_Type:

  Population-specific discard length composition type, in the same form
  as `FishAgeComps_Type` (default = `"none"` for every fleet and year).

- ...:

  Starting values for the overdispersion and correlation parameters.

## Value

Updated `input_list` with fishery index and composition data, parameters
and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
