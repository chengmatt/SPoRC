# Set up survey indices and composition data

Sets up the observed survey indices (aggregated and at age), age and
length compositions, and conditional age-at-length data, for both the
pooled and population-specific data sources, with their likelihoods,
overdispersion parameters and mapping. Input sample sizes left as `NULL`
are summed from the observed compositions each year. Call after
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Usage

``` r
Setup_Mod_SrvIdx_and_Comps(
  input_list,
  ObsSrvIdx,
  ObsSrvIdx_SE,
  UseSrvIdx,
  ObsSrvIdxAA = NULL,
  UseSrvIdxAA = NULL,
  ObsSrvIdxAA_SE = NULL,
  ObsSrvIdxAA_pop = NULL,
  UseSrvIdxAA_pop = NULL,
  ObsSrvIdxAA_pop_SE = NULL,
  sigmaSrvIdxAA_key = NULL,
  sigmaSrvIdxAA_spec = "est",
  sigmaSrvIdxAA_pop_key = NULL,
  sigmaSrvIdxAA_pop_spec = "est",
  SrvIdxAA_Type = "spltRaggS",
  SrvIdxAA_pop_Type = "spltRaggS",
  SrvIdxAA_LikeType = "lognormal",
  SrvIdxAA_pop_LikeType = "lognormal",
  SrvIdxAA_sigma_form = "none",
  SrvIdxAA_pop_sigma_form = "none",
  AgeObsCorr_srv_idx = "iid",
  AgeObsCorr_srv_idx_pop = "iid",
  rho_srv_idx_spec = NULL,
  rho_srv_idx_pop_spec = NULL,
  sigmaSrvIdx_spec = "fix",
  sigmaSrvIdx_map = NULL,
  sigmaSrvIdx_pop_spec = "fix",
  sigmaSrvIdx_pop_map = NULL,
  ObsSrvIdx_pop = NULL,
  ObsSrvIdx_pop_SE = NULL,
  UseSrvIdx_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_srv_fleets)),
  srv_idx_type,
  ObsSrvAgeComps,
  UseSrvAgeComps,
  ObsSrvLenComps,
  UseSrvLenComps,
  ISS_SrvAgeComps = NULL,
  ISS_SrvLenComps = NULL,
  SrvAgeComps_LikeType,
  SrvLenComps_LikeType,
  SrvAgeComps_Type,
  SrvLenComps_Type,
  ObsSrvAgeComps_pop = NULL,
  UseSrvAgeComps_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_srv_fleets)),
  ISS_SrvAgeComps_pop = NULL,
  ObsSrvLenComps_pop = NULL,
  UseSrvLenComps_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_srv_fleets)),
  ISS_SrvLenComps_pop = NULL,
  SrvAgeComps_pop_LikeType = rep("none", input_list$data$n_srv_fleets),
  SrvLenComps_pop_LikeType = rep("none", input_list$data$n_srv_fleets),
  SrvAgeComps_pop_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_srv_fleets, sep = ""),
  SrvLenComps_pop_Type = paste("none_Year_1-terminal_Fleet_",
    1:input_list$data$n_srv_fleets, sep = ""),
  srv_idx_ages = NULL,
  SrvAgeComps_bins = NULL,
  SrvLenComps_bins = NULL,
  Srv_caal_bins = NULL,
  SrvAgeComps_pop_bins = NULL,
  SrvLenComps_pop_bins = NULL,
  SrvIdx_LikeType = rep("lognormal", input_list$data$n_srv_fleets),
  SrvIdx_seas_Type = NULL,
  SrvIdx_pop_seas_Type = NULL,
  SrvIdxAA_seas_Type = NULL,
  SrvIdxAA_pop_seas_Type = NULL,
  SrvAgeComps_seas_Type = NULL,
  SrvAgeComps_pop_seas_Type = NULL,
  SrvLenComps_seas_Type = NULL,
  SrvLenComps_pop_seas_Type = NULL,
  SrvLenComps_sel = rep("age", input_list$data$n_srv_fleets),
  srv_waa_selected = rep(0, input_list$data$n_srv_fleets),
  SrvIdx_Cov = NULL,
  SrvIdx_Corr = NULL,
  ObsSrv_caal = NULL,
  UseSrv_caal = NULL,
  ISS_Srv_caal = NULL,
  Srv_caal_LikeType = rep("none", input_list$data$n_srv_fleets),
  Srv_caal_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_srv_fleets,
    sep = ""),
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- ObsSrvIdx:

  Observed survey index `[n_regions x n_years x n_seas x n_srv_fleets]`
  (required).

- ObsSrvIdx_SE:

  Standard errors for `ObsSrvIdx`, with the same dimensions (required),
  on the log scale for a lognormal index.

- UseSrvIdx:

  Indicator for whether to fit each index observation
  `[n_regions x n_years x n_seas x n_srv_fleets]` (required).

- ObsSrvIdxAA:

  Observed survey index at age
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_srv_fleets]`
  (default = `NULL`). Supplying this fits the index at age directly,
  with each age its own observation and its own catchability. Ages are
  the columns of the fleet's ageing error matrix, and an index summed
  over sexes goes in the first sex. A fleet uses either this or
  `ObsSrvIdx`, not both.

- UseSrvIdxAA:

  Indicator for whether to fit each index-at-age observation, with the
  same dimensions as `ObsSrvIdxAA` (default = `NULL`).

- ObsSrvIdxAA_SE:

  Standard errors for `ObsSrvIdxAA`, with the same dimensions (default =
  `NULL`). Only used when `SrvIdxAA_sigma_form` uses the reported
  standard errors.

- ObsSrvIdxAA_pop:

  Observed population-specific survey index at age, as `ObsSrvIdxAA`
  with a leading `n_pop` dimension (default = `NULL`).

- UseSrvIdxAA_pop:

  Indicator for whether to fit each population-specific index-at-age
  observation, with the same dimensions as `ObsSrvIdxAA_pop` (default =
  `NULL`).

- ObsSrvIdxAA_pop_SE:

  Standard errors for `ObsSrvIdxAA_pop`, with the same dimensions
  (default = `NULL`). Only used when `SrvIdxAA_pop_sigma_form` uses the
  reported standard errors.

- sigmaSrvIdxAA_key:

  Key for sharing the index-at-age observation error
  `[n_obs_ages x n_sexes x n_srv_fleets]` (default = `NULL`). Equal
  entries share a parameter, `NA` excludes one, and a key shared across
  sexes repeats its entries for each sex. The age shape of catchability
  is set through selectivity (the `"nonparfree"` form in
  [`Setup_Mod_Srvsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md)),
  not here.

- sigmaSrvIdxAA_spec:

  Whether the index-at-age observation error is estimated, `"est"` or
  `"fix"` (default = `"est"`).

- sigmaSrvIdxAA_pop_key:

  Key for sharing the population-specific index-at-age observation
  error, as in `sigmaSrvIdxAA_key` (default = `NULL`).

- sigmaSrvIdxAA_pop_spec:

  Whether the population-specific index-at-age observation error is
  estimated, `"est"` or `"fix"` (default = `"est"`).

- SrvIdxAA_Type:

  Which dimensions the index at age is reported by, as one value for all
  fleets, one value per fleet, or year and fleet specifications such as
  `"spltRaggS_Year_1-20_Fleet_1"` (default = `"spltRaggS"`). Options:

  - `"agg"` (`0`): Summed over regions and sexes

  - `"spltRaggS"` (`1`): Split by region, summed over sexes

  - `"aggRspltS"` (`2`): Summed over regions, split by sex

  - `"spltRspltS"` (`3`): Split by region and sex

  An observation summed over a dimension goes in the first slot of it.

- SrvIdxAA_pop_Type:

  Which dimensions the population-specific index at age is reported by,
  with the same options as `SrvIdxAA_Type` (default = `"spltRaggS"`).

- SrvIdxAA_LikeType:

  Likelihood for the index at age, `"lognormal"` or `"normal"`, one
  value for all fleets or one per fleet (default = `"lognormal"`).

- SrvIdxAA_pop_LikeType:

  Likelihood for the population-specific index at age, `"lognormal"` or
  `"normal"` (default = `"lognormal"`).

- SrvIdxAA_sigma_form:

  Where the index-at-age observation error comes from (default =
  `"none"`). Options:

  - `"none"`: The estimated parameter only

  - `"data"`: The reported standard errors only (`ObsSrvIdxAA_SE`)

  - `"est_additive"`: Both, with the estimated part added

  - `"est_quadrature"`: Both, with the estimated part added in
    quadrature

- SrvIdxAA_pop_sigma_form:

  Where the population-specific index-at-age observation error comes
  from, with the same options as `SrvIdxAA_sigma_form` (default =
  `"none"`).

- AgeObsCorr_srv_idx:

  Correlation across ages for the index at age, one value for all fleets
  or one per fleet (default = `"iid"`). Options:

  - `"iid"`: Independent

  - `"1dar1"`: AR1 across ages

  - `"us"`: Unstructured

  - `"2dar1"`: Separable AR1 across ages and years

  See
  [`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md).

- AgeObsCorr_srv_idx_pop:

  Correlation across ages for the population-specific index at age, with
  the same options as `AgeObsCorr_srv_idx` (default = `"iid"`).

- rho_srv_idx_spec:

  How the index-at-age correlation parameters
  `[n_regions x n_sexes x n_srv_fleets]` are estimated (default =
  `NULL`, which is `"est_shared_r_s"`, one per fleet). Options:

  - `"est_all"`: One for each region, sex and fleet

  - `"est_shared_<dims>"`: Shared across the dimensions named, from `r`
    (region), `s` (sex) and `f` (fleet), in that order and joined by
    underscores (e.g., `"est_shared_r_f"`)

  - `"fix"`: Fixed at the starting values

- rho_srv_idx_pop_spec:

  How the population-specific index-at-age correlation parameters are
  estimated (default = `NULL`, which is `"est_shared_p_r_s"`, one per
  fleet). Same options as `rho_srv_idx_spec`, and can also be shared
  across `p` (population), which comes first.

- sigmaSrvIdx_spec:

  How the survey index observation error is estimated, one value per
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

- sigmaSrvIdx_map:

  Groups of fleets that share one `ln_sigmaSrvIdx` parameter, length
  `n_srv_fleets`, where fleets with the same value share a parameter and
  `NA` is fixed at its starting value (default = `NULL`, one parameter
  per fleet).

- sigmaSrvIdx_pop_spec:

  How the population-specific survey index observation error is
  estimated, with the same options as `sigmaSrvIdx_spec` (default =
  `"fix"`).

- sigmaSrvIdx_pop_map:

  Groups of fleets that share one `ln_sigmaSrvIdx_pop` parameter, as in
  `sigmaSrvIdx_map` (default = `NULL`, one parameter per fleet).

- ObsSrvIdx_pop:

  Observed population-specific survey index
  `[n_pop x n_regions x n_years x n_seas x n_srv_fleets]` (default =
  `NULL`).

- ObsSrvIdx_pop_SE:

  Standard errors for `ObsSrvIdx_pop`, with the same dimensions (default
  = `NULL`).

- UseSrvIdx_pop:

  Indicator for whether to fit each population-specific index
  observation `[n_pop x n_regions x n_years x n_seas x n_srv_fleets]`
  (default = all `0`).

- srv_idx_type:

  Index units for each fleet (required). Options:

  - `"abd"` (`0`): Abundance

  - `"biom"` (`1`): Biomass

  - `"none"` (`999`): No index

- ObsSrvAgeComps:

  Observed survey age compositions
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_srv_fleets]`
  (required), as counts or proportions (with proportions, supply
  `ISS_SrvAgeComps`). Ages are the observed ages of the ageing error
  matrix.

- UseSrvAgeComps:

  Indicator for whether to fit each age composition
  `[n_regions x n_years x n_seas x n_srv_fleets]` (required).

- ObsSrvLenComps:

  Observed survey length compositions
  `[n_regions x n_years x n_seas x n_lens x n_sexes x n_srv_fleets]`
  (required), where the length bins are the model's, or the columns of
  `LenBinMap` when given. Only checked when `fit_lengths = 1`.

- UseSrvLenComps:

  Indicator for whether to fit each length composition
  `[n_regions x n_years x n_seas x n_srv_fleets]` (required).

- ISS_SrvAgeComps:

  Input sample sizes for the age compositions
  `[n_regions x n_years x n_seas x n_sexes x n_srv_fleets]` (default =
  `NULL`, summed from `ObsSrvAgeComps` following the composition type).

- ISS_SrvLenComps:

  Input sample sizes for the length compositions
  `[n_regions x n_years x n_seas x n_sexes x n_srv_fleets]` (default =
  `NULL`, summed from `ObsSrvLenComps` following the composition type).

- SrvAgeComps_LikeType:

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

- SrvLenComps_LikeType:

  Likelihood for the length compositions, with the same options as
  `SrvAgeComps_LikeType` (required).

- SrvAgeComps_Type:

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

- SrvLenComps_Type:

  Length composition type by year and fleet, in the same form as
  `SrvAgeComps_Type` (required).

- ObsSrvAgeComps_pop:

  Observed population-specific survey age compositions
  `[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_srv_fleets]`
  (default = `NULL`). Required when any `UseSrvAgeComps_pop = 1`.

- UseSrvAgeComps_pop:

  Indicator for whether to fit each population-specific age composition
  `[n_pop x n_regions x n_years x n_seas x n_srv_fleets]` (default = all
  `0`).

- ISS_SrvAgeComps_pop:

  Input sample sizes for the population-specific age compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_srv_fleets]`
  (default = `NULL`, summed from `ObsSrvAgeComps_pop`).

- ObsSrvLenComps_pop:

  Observed population-specific survey length compositions
  `[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x n_srv_fleets]`
  (default = `NULL`). Required when `fit_lengths = 1` and any
  `UseSrvLenComps_pop = 1`.

- UseSrvLenComps_pop:

  Indicator for whether to fit each population-specific length
  composition `[n_pop x n_regions x n_years x n_seas x n_srv_fleets]`
  (default = all `0`).

- ISS_SrvLenComps_pop:

  Input sample sizes for the population-specific length compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_srv_fleets]`
  (default = `NULL`, summed from `ObsSrvLenComps_pop`).

- SrvAgeComps_pop_LikeType:

  Likelihood for the population-specific age compositions, with the same
  options as `SrvAgeComps_LikeType` (default = `"none"` for every
  fleet).

- SrvLenComps_pop_LikeType:

  Likelihood for the population-specific length compositions, with the
  same options as `SrvAgeComps_LikeType` (default = `"none"` for every
  fleet).

- SrvAgeComps_pop_Type:

  Population-specific age composition type, in the same form as
  `SrvAgeComps_Type` (default = `"none"` for every fleet and year).

- SrvLenComps_pop_Type:

  Population-specific length composition type, in the same form as
  `SrvAgeComps_Type` (default = `"none"` for every fleet and year).

- srv_idx_ages:

  Ages that contribute to each fleet's index, as a list with one element
  per fleet (age indices, or `NULL` for all ages) or an array
  `[n_ages x n_srv_fleets]` of 0/1 weights (default = `NULL`, all ages).
  The compositions are not affected. Restricting a fleet to one age
  gives an index of that age alone, such as an age-1 acoustic index.

- SrvAgeComps_bins:

  Age bins each fleet's age compositions are fit over, as a list with
  one element per fleet (bin indices, or `NULL` for all bins) or an
  array `[n_obs_ages x n_srv_fleets]` of 0/1 weights (default = `NULL`,
  all bins). Bins are the observed ages, after any ageing error. The
  observed and expected compositions are both renormalized over the bins
  kept, and each fleet must keep at least two bins. For compositions
  joint across sexes, the bins are dropped from each sex, so the sex
  ratio is the ratio within the bins kept.

- SrvLenComps_bins:

  Length bins each fleet's length compositions are fit over, as in
  `SrvAgeComps_bins` (default = `NULL`, all bins). Bins are the observed
  length bins, after any `LenBinMap`.

- Srv_caal_bins:

  Age bins each fleet's conditional age-at-length data are fit over, as
  in `SrvAgeComps_bins` and applied to every length bin (default =
  `NULL`, all bins).

- SrvAgeComps_pop_bins:

  Age bins each fleet's population-specific age compositions are fit
  over, as in `SrvAgeComps_bins` (default = `NULL`, all bins).

- SrvLenComps_pop_bins:

  Length bins each fleet's population-specific length compositions are
  fit over, as in `SrvLenComps_bins` (default = `NULL`, all bins).

- SrvIdx_LikeType:

  Likelihood for each fleet's index (default = `"lognormal"` for every
  fleet). Options:

  - `"lognormal"` (`0`): Lognormal, with standard errors on the log
    scale

  - `"normal"` (`1`): Normal, on the arithmetic scale

  - `"mvn"` (`2`): Multivariate normal on the arithmetic scale, with a
    fixed covariance from `SrvIdx_Cov`

  One-step-ahead residuals are only available for lognormal fleets. The
  population-specific index uses the same likelihood, except under
  `"mvn"`, where it stays lognormal.

- SrvIdx_seas_Type:

  Whether the survey index is fit by season or once a year in a seasonal
  model, one value for all fleets or one per fleet (default = `NULL`,
  `"spltSeas"` for every fleet). Options:

  - `"spltSeas"` (`0`): Fit in the season of the observation

  - `"aggSeas"` (`1`): Prediction summed over the seasons of the year
    and fit to one observation

  Under `"aggSeas"`, the observation sits in one season, and only that
  season can be turned on in each region and year of the matching `Use`
  array. The same options apply to the other `_seas_Type` arguments.

- SrvIdx_pop_seas_Type:

  Whether the population-specific survey index is fit by season or once
  a year, with the same options as `SrvIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- SrvIdxAA_seas_Type:

  Whether the survey index at age observations are fit by season or once
  a year, with the same options as `SrvIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- SrvIdxAA_pop_seas_Type:

  Whether the population-specific survey index at age observations are
  fit by season or once a year, with the same options as
  `SrvIdx_seas_Type` (default = `NULL`, `"spltSeas"`).

- SrvAgeComps_seas_Type:

  Whether the survey age compositions are fit by season or once a year,
  with the same options as `SrvIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- SrvAgeComps_pop_seas_Type:

  Whether the population-specific survey age compositions are fit by
  season or once a year, with the same options as `SrvIdx_seas_Type`
  (default = `NULL`, `"spltSeas"`).

- SrvLenComps_seas_Type:

  Whether the survey length compositions are fit by season or once a
  year, with the same options as `SrvIdx_seas_Type` (default = `NULL`,
  `"spltSeas"`).

- SrvLenComps_pop_seas_Type:

  Whether the population-specific survey length compositions are fit by
  season or once a year, with the same options as `SrvIdx_seas_Type`
  (default = `NULL`, `"spltSeas"`).

- SrvLenComps_sel:

  Whether length-based selectivity is applied at age or at length, for
  each fleet (default = `"age"` for every fleet). Options:

  - `"age"` (`0`): Selectivity applied at age, then fish are spread over
    lengths

  - `"length"` (`1`): Fish spread over lengths first, then selectivity
    applied at length, so the longer fish of an age are selected more
    often

  Requires length-based survey selectivity, and uses the survey's own
  age-length key at `t_srv`.

- srv_waa_selected:

  Indicator for whether a biomass index uses the mean weight of the fish
  the survey selects at each age, \\\sum_l P(l \mid a) s(l) w(l) /
  \sum_l P(l \mid a) s(l)\\, rather than the population mean weight, for
  each fleet (default = `0` for every fleet). Requires weight at age
  from a growth model and length-based survey selectivity.

- SrvIdx_Cov:

  Fixed covariance matrices for `"mvn"` fleets, as a list with one
  element per fleet (`NULL` for other fleets) (default = `NULL`). Each
  matrix is square, with one row per fitted observation, ordered as they
  appear in that fleet's `UseSrvIdx` (region varying fastest, then year,
  then season).

- SrvIdx_Corr:

  Correlation between any two index observations of each `"mvn"` fleet
  `[n_srv_fleets]`, from 0 to less than 1, and `NA` for fleets that use
  `SrvIdx_Cov` (default = `NULL`). The covariance is built from this and
  `ObsSrvIdx_SE`, on the arithmetic scale.

- ObsSrv_caal:

  Observed conditional age-at-length
  `[n_regions x n_years x n_seas x n_caal_lens x n_obs_ages x n_sexes x n_srv_fleets]`
  (default = `NULL`, no CAAL data). Each length row is the age
  composition of the fish aged from that length bin.

- UseSrv_caal:

  Indicator for whether to fit each length bin
  `[n_regions x n_years x n_seas x n_caal_lens x n_srv_fleets]` (default
  = `NULL`). Length bins with no aged fish are skipped.

- ISS_Srv_caal:

  Input sample sizes, the number of fish aged in each length bin
  `[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_srv_fleets]`
  (default = `NULL`, summed from `ObsSrv_caal`).

- Srv_caal_LikeType:

  Likelihood for the conditional age-at-length data, one value per fleet
  (default = `"none"` for every fleet). Options:

  - `"none"` (`999`): Not fit

  - `"Multinomial"` (`0`): Multinomial

  - `"Dirichlet-Multinomial"` (`1`): Dirichlet-multinomial

  The logistic normal forms are not available, since each length bin's
  age sample is generally small with many zeros.

- Srv_caal_Type:

  Conditional age-at-length composition type, in the same form as
  `SrvAgeComps_Type` (default = `"none"` for every fleet and year).

- ...:

  Starting values for the overdispersion and correlation parameters.

## Value

Updated `input_list` with survey index and composition data, parameters
and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
