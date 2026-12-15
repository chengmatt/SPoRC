# Map the fishery tag reporting rates

Helper function used by
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
to build the map for `conv_tag_fish_reporting_pars`
`[n_regions x max_tagrep_blocks x n_fish_fleets]`, logit scale.
Reporting rates are estimated only for fleets with
`use_conv_fish_tagging = 1`, and only under the likelihoods conditioned
on releases (`0`, `1`, `2`, `4`).

## Usage

``` r
do_conv_tag_fish_reporting_pars_mapping(input_list, conv_tagrep_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- conv_tagrep_spec:

  How the reporting rates are shared. Options:

  - `"est_all"`: One per region, fleet and block

  - `"est_shared_r"`: Shared across regions within each fleet and block

  - `"est_shared_f"`: Shared across tagging fleets within each region
    and block

  - `"est_shared_r_f"`: Shared across regions and tagging fleets within
    each block

  - `"fix"`: Fixed at their starting values

  The shared options need the same blocks in every region or fleet that
  is shared.

## Value

Updated `input_list` with `$map$conv_tag_fish_reporting_pars`.
