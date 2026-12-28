# Get design matrices for CTMC movement

Builds the design matrices for the diffusion and preference parts of a
continuous time Markov chain (CTMC) movement model from their formulas.

## Usage

``` r
get_movement_dp_design_matrix(data, preference_formula, diffusion_formula)
```

## Arguments

- data:

  A `data.frame` of the CTMC covariates, including every variable in
  `diffusion_formula` and `preference_formula`. When it has rows for
  projected years, `model_year` is each row's own year and `years` is at
  most the last fitted year.

- preference_formula:

  Formula for the linear predictor of movement preference (taxis).

- diffusion_formula:

  Formula for the linear predictor of diffusion rates.

## Value

A list with

- `n_theta`:

  Number of diffusion parameters (columns of `X_zk`)

- `n_gamma`:

  Number of preference parameters (columns of `W_zk`)

- `X_zk`:

  Diffusion design matrix

- `W_zk`:

  Preference (taxis) design matrix
