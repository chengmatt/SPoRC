# Arguments of a model function from the data and parameter lists

Matches each argument of `fn` by name, taking a value in `...` first,
then the parameter list, then the data list. Arguments found nowhere
keep the function's own default.

## Usage

``` r
match_model_args(fn, data, pars, ...)
```

## Arguments

- fn:

  A model function, such as
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- data:

  Data list from the fitted model.

- pars:

  Parameter list at the fitted values.

- ...:

  Values for arguments the lists do not have, or have under another
  name.

## Value

Named list for `do.call(fn, ...)`.
