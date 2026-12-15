# Process error parameters at a penalty weight

A penalty multiplied by `wt` is the density of the same process with its
variance divided by `wt`. Each log sd is lowered by `log(wt) / 2` under
iid, random walk or separable AR1, and the 3D GMRF log variance by
`log(wt)`. Correlations are unchanged.

## Usage

``` r
pe_pars_at_weight(pe_pars, PE_model, wt)
```

## Arguments

- pe_pars:

  Process error parameters for one region and fleet
  `[1 x 1 x n_pars x n_sexes]`.

- PE_model:

  Process code, as in
  [`Get_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md).

- wt:

  Penalty weight.

## Value

`pe_pars` at that weight.
