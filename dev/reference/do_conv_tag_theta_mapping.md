# Map the tag recapture overdispersion

Helper function used by
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
to build the map for `ln_conv_fish_tag_theta`. It is estimated under the
negative binomial and Dirichlet-multinomial likelihoods (`1`, `4`, `5`),
and mapped off under the Poisson and multinomial likelihoods or when no
fleet uses conventional tagging.

## Usage

``` r
do_conv_tag_theta_mapping(input_list)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

## Value

Updated `input_list` with `$map$ln_conv_fish_tag_theta`.
