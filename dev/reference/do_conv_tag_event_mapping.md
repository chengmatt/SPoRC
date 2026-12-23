# Map a tag parameter with one value per release event

Helper function used by
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
to build the map for initial tag-induced mortality
(`ln_init_conv_tag_mort`) or chronic tag shedding (`ln_conv_tag_shed`).
The parameter is mapped off when no fleet uses conventional tagging.

## Usage

``` r
do_conv_tag_event_mapping(input_list, par_name, spec, label)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- par_name:

  Parameter to map, `"ln_init_conv_tag_mort"` or `"ln_conv_tag_shed"`.

- spec:

  How the parameter is estimated. Options:

  - `"fix"`: Fixed at its starting values

  - `"est_shared"`: One value shared across release events

  - `"est_all"`: One value per release event, which warns since it is
    often not identifiable

- label:

  Name of the parameter in messages.

## Value

Updated `input_list` with the map for `par_name`.
