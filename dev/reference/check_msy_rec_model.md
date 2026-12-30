# Stop MSY reference points for a mean recruitment model

Stops with an error when an MSY reference point is requested from a
model fitted with `rec_model = "mean_rec"`, since no stock-recruitment
curve was estimated and the result would otherwise be a Beverton-Holt
reference point at the default steepness. SPR reference points can be
used instead, since they scale spawning biomass per recruit by mean
recruitment.

## Usage

``` r
check_msy_rec_model(what, rec_model)
```

## Arguments

- what:

  Requested reference point, after the deprecated `BH_` names are mapped
  to their current names.

- rec_model:

  Recruitment model: `0` mean recruitment, `1` Beverton-Holt, `2`
  Ricker.

## Value

`invisible(NULL)` when the request is valid, otherwise an error.
