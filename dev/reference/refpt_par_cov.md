# Joint covariance of the fitted parameters and random effects

Returns the covariance of the fixed effects for a model without random
effects, or the joint precision of the fixed and random effects
otherwise, since the reference points use terminal year quantities that
can depend on random effects. The precision is left sparse and is not
inverted.

## Usage

``` r
refpt_par_cov(obj, sd_rep = NULL)
```

## Arguments

- obj:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- sd_rep:

  `sdreport` to reuse (default = `NULL`, which uses `obj$sdrep` or
  computes one). Must include `jointPrecision` when the model has random
  effects.

## Value

A list with `kind` (`"cov"` or `"prec"`), `mat` (the matrix) and `n`
(its dimension).
