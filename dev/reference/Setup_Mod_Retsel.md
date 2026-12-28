# Set up fishery retention

Sets up the retention forms, time blocks, continuous time variation,
deviations and parameters. Called by
[`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
where the arguments are described in more detail.

## Usage

``` r
Setup_Mod_Retsel(
  input_list,
  cont_tv_ret_sel,
  ret_sel_blocks,
  ret_sel_model,
  retsel_pe_pars_spec,
  ret_fixed_sel_pars_spec,
  ret_sel_devs_spec,
  ret_sel_corr_opt_semipar,
  Use_ret_selex_prior,
  ret_selex_prior,
  retsel_devs_shared_bins,
  ret_selex_type,
  use_fixed_ret_sel,
  ret_sel_input,
  ret_sel_bin_dev_bins = NULL,
  cont_tv_retsel_bin_devs = rep("none", input_list$data$n_fish_fleets),
  retsel_pe_wt = rep(1, input_list$data$n_fish_fleets),
  retsel_rw_init_sigma = rep(5, input_list$data$n_fish_fleets),
  retsel_dont_est_dev_first = rep(0, input_list$data$n_fish_fleets),
  ret_sel_nonpar_est_bins,
  ret_sel_sex_offset = rep("none", input_list$data$n_fish_fleets),
  ret_sel_mean_std = rep("all_years", input_list$data$n_fish_fleets),
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- cont_tv_ret_sel:

  Continuous time variation in retention for each fleet, specified as
  `"<type>_Fleet_<f>"`. Options: `"none"`, `"iid"`, `"rw"`, `"3dmarg"`,
  `"3dcond"` or `"2dar1"`.

- ret_sel_blocks:

  Retention time blocks for each fleet, specified as `"none_Fleet_<f>"`
  or `"Block_<b>_Year_<start>-<end>_Fleet_<f>"`.

- ret_sel_model:

  Retention form for each fleet (and block), with the same options as
  `fish_sel_model` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- retsel_pe_pars_spec:

  How the retention process error parameters are estimated for each
  fleet.

- ret_fixed_sel_pars_spec:

  How the retention parameters are estimated for each fleet.

- ret_sel_devs_spec:

  How the retention deviations are estimated for each fleet.

- ret_sel_corr_opt_semipar:

  Which retention correlations are turned off under semi-parametric time
  variation, one per fleet.

- Use_ret_selex_prior:

  Whether priors are used on the retention parameters, `0` or `1`.

- ret_selex_prior:

  Data frame of retention priors, as `fish_selex_prior` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- retsel_devs_shared_bins:

  List of bins that share one retention deviation series.

- ret_selex_type:

  Whether retention is age or length based. Options: `"age"` (`0`) or
  `"length"` (`1`).

- use_fixed_ret_sel:

  Whether retention is fixed at `ret_sel_input` for each fleet, `0` or
  `1`.

- ret_sel_input:

  Fixed retention
  `[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_fish_fleets]`.

- ret_sel_bin_dev_bins:

  List with one element per fleet of the bins that take a freely
  estimated value each year, or `NULL` for none (default = `NULL`).

- cont_tv_retsel_bin_devs:

  Process error for the `ret_sel_bin_dev_bins` deviations for each fleet
  (default = `"none"`). Options: `"none"`, `"iid"` or `"rw"`.

- retsel_pe_wt:

  Weight on the retention process error likelihood for each fleet
  (default = `1`).

- retsel_rw_init_sigma:

  Standard deviation for the first year of a random walk on retention
  for each fleet (default = `5`). `NA` starts the walk at zero.

- retsel_dont_est_dev_first:

  Whether the retention deviations start in year 2 for each fleet
  (default = `0`). Options: `0` (no) or `1` (yes).

- ret_sel_nonpar_est_bins:

  Bins that share a parameter in non-parametric retention, by fleet and
  block.

- ret_sel_sex_offset:

  How retention is linked across sexes for each fleet (default =
  `"none"`), as `fish_sel_sex_offset` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- ret_sel_mean_std:

  Whether semi-parametric retention is divided by its mean over all
  fitted years and bins for each fleet (default = `"all_years"`), as
  `fish_sel_mean_std` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- ...:

  Optional starting values for the retention parameters and deviations.

## Value

Updated `input_list` with retention data, parameters and mapping.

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
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
