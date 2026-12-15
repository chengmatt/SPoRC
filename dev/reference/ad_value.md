# Get the plain values of model quantities

Returns plain numbers in place of RTMB model quantities, so that a
harvest control rule or constraint can compare stock status or catch
with `if`. Only the comparison uses the plain values, while the quantity
itself is still differentiated wherever the rule uses it in arithmetic.
Lists are read element by element, and plain numbers are returned
unchanged.

## Usage

``` r
ad_value(x)
```

## Arguments

- x:

  A model quantity (number, vector or array), a list of them, or any
  other R object.

## Value

`x` with the same dimensions and names, with plain numbers in place of
model quantities.

## Details

Note that RTMB builds the model once, so the outcome of the comparison
is the one at the values the model was built at. With a projection set
up by
[`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
builds the model again at the estimates. Otherwise, users will need to
build the model again at the estimates themselves.

## Examples

``` r
ad_value(list(a = 1:3, b = NULL)) # unchanged outside the model
#> $a
#> [1] 1 2 3
#> 
#> $b
#> NULL
#> 
```
