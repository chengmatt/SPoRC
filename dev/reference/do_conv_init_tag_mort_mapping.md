# Map the initial tag-induced mortality

Helper function used by
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
to build the map for `ln_init_conv_tag_mort`, one value per release
event. The parameter is mapped off when no fleet uses conventional
tagging.

## Usage

``` r
do_conv_init_tag_mort_mapping(input_list, init_conv_tag_mort_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- init_conv_tag_mort_spec:

  How the initial tag-induced mortality is estimated. Options:

  - `"fix"`: Fixed at its starting values

  - `"est_shared"`: One value shared across release events

  - `"est_all"`: One value per release event, which warns since it is
    often not identifiable

## Value

Updated `input_list` with `$map$ln_init_conv_tag_mort`.
