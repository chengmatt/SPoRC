# Optimize a reference point model

Builds the RTMB objective for a reference point model, minimizes it with
[`nlminb`](https://rdrr.io/r/stats/nlminb.html), and adds the report and
`sdreport` to the object.

## Usage

``` r
optim_ref_pts(model_name, data_list, pars_list)
```

## Arguments

- model_name:

  Reference point model function, such as `single_region_SPR`,
  `global_SPR`, `global_Fmsy` or `local_Fmsy_sglpop`.

- data_list:

  Named list of data passed to `model_name` (e.g., selectivity, natural
  mortality, weight-at-age, maturity and movement).

- pars_list:

  Named list of starting values for the estimated parameters, such as
  `log_F_x` or `log_Fmsy`.

## Value

The RTMB object from `MakeADFun`, with three elements added:

- `optim`:

  Output from [`nlminb`](https://rdrr.io/r/stats/nlminb.html).

- `rep`:

  Report evaluated at `$env$last.par.best`.

- `sd_rep`:

  Output from `sdreport`.
