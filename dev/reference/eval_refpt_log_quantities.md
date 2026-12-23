# Evaluate reference point quantities at a trial parameter vector

Rebuilds the report at `par_vec`, calls
[`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
and returns the reference points (and any extra quantities) on the log
scale.

## Usage

``` r
eval_refpt_log_quantities(
  obj,
  par_vec,
  refpt_args,
  extra_quantities = NULL,
  keep = NULL
)
```

## Arguments

- obj:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- par_vec:

  Parameter vector, ordered as `obj$env$last.par.best`.

- refpt_args:

  List of arguments passed to
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md).

- extra_quantities:

  Function of `(rep, refpts)` returning a named vector of extra positive
  quantities (default = `NULL`).

- keep:

  Names of the quantities to keep (default = `NULL`, which keeps all).

## Value

Named numeric vector on the log scale.
