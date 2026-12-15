# Threshold harvest control rule

A threshold harvest control rule, which gives the target F (`frp`) when
spawning biomass is above the biomass reference point (`brp`), no
fishing when it is below `alpha * brp`, and a linear ramp in between.
This can be passed as `hcr_function` in
[`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md)
or as `HCR_function` in
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).
Note that stock status is compared with
[`ad_value`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md),
so the rule can also be used inside the model, where
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
builds the projection at the estimates so that the rule is evaluated at
the estimated stock.

## Usage

``` r
hcr_threshold(x, frp, brp, alpha = 0.05)
```

## Arguments

- x:

  Spawning biomass.

- frp:

  Fishing mortality reference point (the target F).

- brp:

  Biomass reference point.

- alpha:

  Fraction of `brp` below which F is zero (default = `0.05`).

## Value

The F to apply. Inside the model it still depends on `x` and `frp`, so
`sdreport` includes their uncertainty.

## See also

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md)

## Examples

``` r
hcr_threshold(x = 80, frp = 0.1, brp = 100) # on the ramp: 0.1 * (0.8 - 0.05) / 0.95
#> [1] 0.07894737
```
