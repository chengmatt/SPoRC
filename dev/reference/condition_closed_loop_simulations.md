# Set up the simulation list for closed-loop simulations

Creates and conditions a simulation list for closed-loop simulations
from a fitted assessment. Historical years are conditioned on the fitted
model's report, while projection years are extended with the `*_fill`
options or with inputs supplied through `...`, which replace what is
built from the fit.

## Usage

``` r
condition_closed_loop_simulations(
  closed_loop_yrs,
  n_sims,
  data,
  parameters,
  mapping,
  sd_rep,
  rep,
  random = random,
  FishIdx_SE_fill = "mean",
  SrvIdx_SE_fill = "mean",
  FishIdx_SE_pop_fill = "mean",
  SrvIdx_SE_pop_fill = "mean",
  ISS_FishAgeComps_fill = "mean",
  ISS_FishLenComps_fill = "mean",
  ISS_FishAgeComps_discard_fill = "mean",
  ISS_FishLenComps_discard_fill = "mean",
  ISS_SrvAgeComps_fill = "mean",
  ISS_SrvLenComps_fill = "mean",
  ISS_FishAgeComps_pop_fill = "mean",
  ISS_FishLenComps_pop_fill = "mean",
  ISS_FishAgeComps_discard_pop_fill = "mean",
  ISS_FishLenComps_discard_pop_fill = "mean",
  ISS_SrvAgeComps_pop_fill = "mean",
  ISS_SrvLenComps_pop_fill = "mean",
  ...
)
```

## Arguments

- closed_loop_yrs:

  Number of projection years beyond the fitted years (required).

- n_sims:

  Number of simulation replicates (required).

- data:

  Data list from the fitted model.

- parameters:

  Parameter list from the fitted model.

- mapping:

  Mapping list from the fitted model.

- sd_rep:

  `sdreport` object from the fitted model.

- rep:

  Report list from the fitted model.

- random:

  Character vector of random effects estimated (required).

- FishIdx_SE_fill:

  How the fishery index standard errors are extended into the projection
  years (default = `"mean"`). Options:

  - `"zeros"`: Filled with zeros

  - `"last"`: The last year with observations is repeated

  - `"mean"`: Mean across years, excluding zeros and `NA`

  - A number: Filled with that constant

  An array is taken as the full `ObsFishIdx_SE`, and no fill is applied.

- SrvIdx_SE_fill:

  How the survey index standard errors are extended, with the options of
  `FishIdx_SE_fill` (default = `"mean"`).

- FishIdx_SE_pop_fill:

  How the population-specific fishery index standard errors are
  extended, with the options of `FishIdx_SE_fill` (default = `"mean"`).

- SrvIdx_SE_pop_fill:

  How the population-specific survey index standard errors are extended,
  with the options of `FishIdx_SE_fill` (default = `"mean"`).

- ISS_FishAgeComps_fill:

  How the fishery age composition input sample sizes are extended
  (default = `"mean"`). Options are those of `FishIdx_SE_fill`, or
  `"F_pattern"`, which scales the sample sizes with the fishing
  mortality simulated in the closed loop (see
  [`predict_sim_fish_iss_fmort`](https://chengmatt.github.io/SPoRC/dev/reference/predict_sim_fish_iss_fmort.md)).

- ISS_FishLenComps_fill:

  How the fishery length composition input sample sizes are extended,
  with the options of `ISS_FishAgeComps_fill` (default = `"mean"`).

- ISS_FishAgeComps_discard_fill:

  How the discard age composition input sample sizes are extended, with
  the options of `ISS_FishAgeComps_fill` (default = `"mean"`).

- ISS_FishLenComps_discard_fill:

  How the discard length composition input sample sizes are extended,
  with the options of `ISS_FishAgeComps_fill` (default = `"mean"`).

- ISS_SrvAgeComps_fill:

  How the survey age composition input sample sizes are extended, with
  the options of `FishIdx_SE_fill` (default = `"mean"`).

- ISS_SrvLenComps_fill:

  How the survey length composition input sample sizes are extended,
  with the options of `FishIdx_SE_fill` (default = `"mean"`).

- ISS_FishAgeComps_pop_fill:

  How the population-specific fishery age composition input sample sizes
  are extended, with the options of `ISS_FishAgeComps_fill` (default =
  `"mean"`).

- ISS_FishLenComps_pop_fill:

  How the population-specific fishery length composition input sample
  sizes are extended, with the options of `ISS_FishAgeComps_fill`
  (default = `"mean"`).

- ISS_FishAgeComps_discard_pop_fill:

  How the population-specific discard age composition input sample sizes
  are extended, with the options of `ISS_FishAgeComps_fill` (default =
  `"mean"`).

- ISS_FishLenComps_discard_pop_fill:

  How the population-specific discard length composition input sample
  sizes are extended, with the options of `ISS_FishAgeComps_fill`
  (default = `"mean"`).

- ISS_SrvAgeComps_pop_fill:

  How the population-specific survey age composition input sample sizes
  are extended, with the options of `FishIdx_SE_fill` (default =
  `"mean"`).

- ISS_SrvLenComps_pop_fill:

  How the population-specific survey length composition input sample
  sizes are extended, with the options of `FishIdx_SE_fill` (default =
  `"mean"`).

- ...:

  Optional named inputs that replace what is built from the fit. Any
  argument of
  [`Setup_Sim_Fishing`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
  [`Setup_Sim_Survey`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
  [`Setup_Sim_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
  [`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md)
  or
  [`Setup_Sim_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md)
  may be supplied, for example `Fmort_input`, `fish_sel_input`,
  `fish_q_input`, `srv_sel_input`, `srv_q_input`, `WAA_input`,
  `MatAA_input`, `natmort_input`, `R0_input`, `rinit_input`, `h_input`,
  `Rec_input`, `conv_tag_fish_reporting_input` and `Movement`. These
  need to be dimensioned with `length(data$years) + closed_loop_yrs`
  years and `n_sims` replicates. `bias_correct_pe` and `bias_correct_oe`
  (see
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md))
  may also be supplied; otherwise the fit's values are used, as they are
  for `sigmaR_switch`.

## Value

A `sim_list` with the model dimensions, containers, biological inputs,
fishery and survey processes, recruitment, tagging and movement, each
replicated across `n_sims`.

## Details

By default, the biological inputs, selectivity and catchability are
extended at the final estimated year's values, and discard mortality at
each fleet's rate in the last year it fished. Fishing mortality is zero
in the projection years (and can be filled in during the closed loop),
and recruitment is simulated forward unless `Rec_input` is supplied.
Population-specific data sources are given uninformative defaults when
their `Use*_pop` indicators are all zero. Feedback begins in the first
projection year.

Indices are drawn under the fit's likelihood. A multivariate normal
index uses its covariance in the years it covers, and its mean standard
deviation and correlation after that. To draw the projection years from
the covariance as well, supply `SrvIdx_Cov` and `UseSrvIdx` (or
`FishIdx_Cov` and `UseFishIdx`) extended over them. `SrvIdx_CV` and
`SrvIdx_Corr` (or `FishIdx_CV` and `FishIdx_Corr`) can be supplied
instead, where the projection years have a constant coefficient of
variation, and all years the same correlation.

## See also

Other Closed Loop Simulations:
[`catch_to_F_om()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_to_F_om.md),
[`get_closed_loop_reference_points()`](https://chengmatt.github.io/SPoRC/dev/reference/get_closed_loop_reference_points.md)
