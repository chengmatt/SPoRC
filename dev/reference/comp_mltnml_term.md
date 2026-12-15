# One term of the multinomial log likelihood

Returns `sum(obs_w * log(props + const))`, where an empty observed bin
adds zero (rather than `0 * log(0)`, which is `NaN` when
`addtocomp = 0`).

## Usage

``` r
comp_mltnml_term(obs_w, props, const)
```

## Arguments

- obs_w:

  Observed proportions used as weights (with or without `const` added).

- props:

  Expected or observed proportions inside the logarithm.

- const:

  Composition constant (`addtocomp`).

## Value

The sum (scalar).
