# Cap the catch in a projection

Builds a constraint for `F_constraint` in
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).
In years where the retained catch from the rule's F would be above the
cap, F is lowered until the catch equals the cap. Otherwise, F is left
as the rule set it.

## Usage

``` r
catch_cap(cap, scope = "region")
```

## Arguments

- cap:

  Upper limit on retained catch in biomass, in the units of `proj_Catch`
  (required). Under `scope = "region"`, one value for every region and
  year, a vector `[n_regions]`, or a matrix `[n_regions x n_proj_yrs]`
  indexed by the year the catch is taken (as `catch_input` is). Under
  `scope = "global"`, one value or a vector `[n_proj_yrs]`.

- scope:

  Which catch is capped (default = `"region"`). Options:

  - `"region"`: Each region's catch

  - `"global"`: Catch summed across regions, with the capped total
    shared across regions in proportion to the catch from the rule's F.
    Pairs with `fmort_opt = "HCR_global"`, but can be used with any rule

## Value

A function `(F, state)` for `F_constraint`.

## See also

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# a 25 kt cap on every region and year
Do_Population_Projection(..., F_constraint = catch_cap(25))
# a cap on the total catch, compared against one global stock status
Do_Population_Projection(..., fmort_opt = "HCR_global",
                         F_constraint = catch_cap(60, scope = "global"))
} # }
```
