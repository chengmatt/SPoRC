# Generalized RTMB spatial age-structured model

The SPoRC objective function, which
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
passes to `RTMB::MakeADFun`.

## Usage

``` r
SPoRC_rtmb(pars, data)
```

## Arguments

- pars:

  Parameter list.

- data:

  Data list.

## Value

The joint negative log-likelihood (`jnLL`). Model quantities are
reported with
[`RTMB::REPORT`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html) and
[`RTMB::ADREPORT`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html).
