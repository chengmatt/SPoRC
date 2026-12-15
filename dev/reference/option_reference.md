# List every argument of the model setup functions

Builds a table of every argument of the `Setup_Mod_*` functions (except
`input_list` and `verbose`), with its default and the description from
its help page. This table is used to generate the option reference
vignette (`ta_option_reference`).

## Usage

``` r
option_reference(
  stages = c("Setup_Mod_Dim", "Setup_Mod_Rec", "Setup_Mod_Biologicals",
    "Setup_Mod_Movement", "Setup_Mod_Tagging", "Setup_Mod_Catch_and_F",
    "Setup_Mod_FishIdx_and_Comps", "Setup_Mod_SrvIdx_and_Comps",
    "Setup_Mod_Fishsel_and_Q", "Setup_Mod_Srvsel_and_Q", "Setup_Mod_DSEM",
    "Setup_Mod_Weighting", "Setup_Mod_Projection"),
  guide = NULL
)
```

## Arguments

- stages:

  Character vector of setup functions to include (default = every
  `Setup_Mod_*` function, in the order a model is set up).

- guide:

  Path to the options vignette (e.g., `"t_model_options.Rmd"`), used to
  flag which arguments it mentions (default = `NULL`, no check).

## Value

A data frame with one row per argument and columns `stage`, `argument`,
`default` (`"required"` when there is none), `description` and
`in_guide` (`NA` when `guide` is not given).

## Examples

``` r
if (FALSE) { # \dontrun{
ref <- option_reference()
subset(ref, stage == "Tagging")
} # }
```
