# Combine a model function and a data list for RTMB

Returns a function of the parameters alone, `function(p) f(p, d)`, which
is the form `RTMB::MakeADFun` takes.

## Usage

``` r
cmb(f, d)
```

## Arguments

- f:

  Model function of the form `function(pars, data)`, usually
  [`SPoRC_rtmb`](https://chengmatt.github.io/SPoRC/dev/reference/SPoRC_rtmb.md).

- d:

  Data list passed to `f` on every call.

## Value

A function of the parameters, `function(p)`, equal to `f(p, d)`.
