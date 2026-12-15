# Map the chronic tag shedding rate

Helper function used by
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
to build the map for `ln_conv_tag_shed`, one value per release event.
The parameter is mapped off when no fleet uses conventional tagging.

## Usage

``` r
do_conv_tag_shed_mapping(input_list, conv_tag_shed_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- conv_tag_shed_spec:

  How the chronic shedding rate is estimated. Options:

  - `"fix"`: Fixed at its starting values

  - `"est_shared"`: One value shared across release events

  - `"est_all"`: One value per release event, which warns since it is
    often not identifiable

## Value

Updated `input_list` with `$map$ln_conv_tag_shed` and
`$data$map_ln_conv_tag_shed`.
