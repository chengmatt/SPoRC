# Keep the catch in a projection within a band of last year's catch

Builds a constraint for `F_constraint` in
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).
In years where the retained catch from the rule's F would be more than
`down` below or `up` above last year's catch, F is lowered or raised
until the catch is at the nearer edge of the band. Otherwise, F is left
as the rule set it.

## Usage

``` r
catch_stability(down = 0.2, up = 0.2, scope = "region")
```

## Arguments

- down:

  Largest drop in catch from last year, as a fraction between 0 and 1
  (default = `0.2`, so the catch is at least 80 percent of last year's).

- up:

  Largest rise in catch from last year, as a non-negative fraction
  (default = `0.2`). `Inf` allows any rise, so only the floor applies.

- scope:

  Which catch is kept within the band (default = `"region"`). Options:

  - `"region"`: Each region's catch, against its own catch last year

  - `"global"`: Catch summed across regions, against last year's total,
    with the allowed total shared across regions in proportion to the
    catch from the rule's F

## Details

Last year's catch is read from the projection, so in projection year 2
it is the catch of the terminal year (replayed as year 1). A region (or,
under `"global"`, a projection) with no catch last year is left at the
rule's F. Note that when used in a list with
[`catch_cap`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
a floor applied after the cap can raise the catch back above the cap, so
the cap should be placed last.

## See also

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# advice may change by at most 15 percent a year, and never exceed 25 kt
Do_Population_Projection(..., F_constraint = list(catch_stability(down = 0.15, up = 0.15),
                                                  catch_cap(25)))
} # }
```
