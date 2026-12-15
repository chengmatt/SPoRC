# Weight an at-age likelihood component

Helper function used within
[`do_likelihood_profile`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md).
Sums an at-age likelihood component over age and sex within each cell
and then applies the data source's weight, which is how the component
enters `jnLL` in the model.

## Usage

``` r
weight_over_ages(component, weight)
```

## Arguments

- component:

  At-age likelihood array, or `NULL`.

- weight:

  Likelihood weight of the data source.

## Value

The weighted component with age and sex summed out, or `NULL`.
