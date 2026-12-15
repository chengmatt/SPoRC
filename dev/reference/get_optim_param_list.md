# Fill a parameter list with the optimized values

Replaces the starting values in `parameters` with the estimates in
`sd_rep`, following the sharing in `mapping`. Values mapped off with
`NA` keep their starting values.

## Usage

``` r
get_optim_param_list(parameters, mapping, sd_rep, random)
```

## Arguments

- parameters:

  Parameter list used to build the model.

- mapping:

  The mapping list used to build the model.

- sd_rep:

  Output of `RTMB::sdreport` for the fitted model.

- random:

  Character vector of random effect names, which are read from
  `sd_rep$par.random`.

## Value

`parameters` with every estimated value replaced by its estimate.
