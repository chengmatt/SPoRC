# Get the number of observed bins of a composition data source

Helper function that reads the number of bins off the observation array,
or, when the array has no dimensions (a data source with no data), uses
the observed ages of the ageing error or
[`obs_len_bins`](https://chengmatt.github.io/SPoRC/dev/reference/obs_len_bins.md).

## Usage

``` r
obs_bin_count(input_list, obs, dim_i, axis)
```

## Arguments

- input_list:

  Input list, used when `obs` has no dimensions.

- obs:

  Observation array of the data source.

- dim_i:

  Position of the bin dimension in `obs`.

- axis:

  `"age"` or `"len"`.

## Value

Number of observed bins.
