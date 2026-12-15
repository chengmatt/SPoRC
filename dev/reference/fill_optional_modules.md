# Fill in the optional modules when they were not set up

Helper function used by
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).
Movement and tagging are optional, so a one-region model without
[`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
and a model without
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
get those modules turned off, while a model with more than one region
and no movement stops. A module that declared `"dsem"` without a call to
[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
also stops.

## Usage

``` r
fill_optional_modules(data, parameters, mapping)
```

## Arguments

- data:

  List of data given to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- parameters:

  Parameter list given to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- mapping:

  Map list given to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

## Value

List with `data`, `par` and `map`, unchanged where the module was
already set up.
