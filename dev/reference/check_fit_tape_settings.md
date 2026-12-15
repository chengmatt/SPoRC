# Check the tape settings passed to fit_model

Checks `tape_config` and `tmb_config` before the model is built, so that
a misspelled name or a bad value stops with an error naming the
argument.

## Usage

``` r
check_fit_tape_settings(tape_config, tmb_config)
```

## Arguments

- tape_config:

  `NULL` or a named list of `comparison`, `atomic` and `vectorize`, as
  in
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- tmb_config:

  `NULL` or a named list of TMB settings, as in
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

## Value

`NULL`, invisibly. Stops on any name or value not allowed.
