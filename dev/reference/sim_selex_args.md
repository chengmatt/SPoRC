# Arguments to Get_Selex_Array for one fleet type

The same call the estimation model makes for fishery, retention or
survey selectivity, read from the fit's data list and a parameter list.

## Usage

``` r
sim_selex_args(type, data, pars)
```

## Arguments

- type:

  `"fish"`, `"ret"` or `"srv"`.

- data:

  Data list from the fitted model.

- pars:

  Parameter list.

## Value

Named list of
[`Get_Selex_Array`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md)
arguments.
