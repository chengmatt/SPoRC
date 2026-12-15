# Move a mean and sd beta prior so its mode is at a given value

The concentration `mu * (1 - mu) / sd^2 - 1` is kept, and the mean and
sd are recovered as in
[`get_tagrep_prior`](https://chengmatt.github.io/SPoRC/dev/reference/get_tagrep_prior.md).
A beta with no interior mode (concentration at or below two) is returned
as given.

## Usage

``` r
beta_mode_at(mu, sd, x, prior_jacobian = 0)
```

## Arguments

- mu:

  Prior mean, natural scale.

- sd:

  Prior sd, natural scale.

- x:

  Value in (0, 1) to move the mode to.

- prior_jacobian:

  Whether the fit adds the Jacobian of the logit to the prior (default =
  `0`). Under `1`, the mean rather than the mode is moved to `x`.

## Value

The moved `c(mu, sd)`.
