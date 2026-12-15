# Check a composition likelihood setting

Helper function that names the fleets given a value that is not
accepted, and suggests the accepted value when the entry differs only in
case, spacing or punctuation.

## Usage

``` r
check_comp_like_type(
  x,
  what,
  allowed = c("none", "Multinomial", "Dirichlet-Multinomial", "iid-Logistic-Normal",
    "1d-Logistic-Normal", "2d-Logistic-Normal", "iid-Logistic-Normal-miss0",
    "1d-Logistic-Normal-miss0", "2d-Logistic-Normal-miss0"),
  note =
    paste0("The -miss0 forms drop the empty bins and scale the standard deviation by the ",
    "input sample size.")
)
```

## Arguments

- x:

  Value given for each fleet.

- what:

  Argument name used in the message.

- allowed:

  Accepted values, in the order the message lists them (default = the
  nine composition likelihoods, from `"none"` to
  `"2d-Logistic-Normal-miss0"`).

- note:

  Sentence added after the accepted values (default = a note on the
  `miss0` forms).

## Value

`x`, invisibly.
