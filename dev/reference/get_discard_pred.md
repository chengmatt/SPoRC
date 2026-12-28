# Predicted discards for an observation

Discards in numbers or weight are summed from `PredDiscard` over the
populations and seasons the observation covers. A discard fraction is
the total discards over the total catch, each summed over those
populations and seasons first, since fractions do not add.

## Usage

``` r
get_discard_pred(
  PredDiscard,
  CAA,
  DAA,
  dmr,
  WAA_fish,
  units,
  pops,
  r,
  y,
  seasons,
  f,
  WAA_disc = WAA_fish
)
```

## Arguments

- PredDiscard:

  Predicted discards
  `[n_pop x n_regions x n_years x n_seasons x n_fleets]`.

- CAA:

  Retained catch at age
  `[n_pop x n_regions x n_years x n_seasons x n_ages x n_sexes x n_fleets]`.

- DAA:

  Dead discards at age, the same dimensions as `CAA`.

- dmr:

  Discard mortality rate `[n_regions x n_years x n_seasons x n_fleets]`,
  used to raise dead discards to total discards.

- WAA_fish:

  Fishery weight at age, the same dimensions as `CAA`. Only used for a
  fraction of weight.

- units:

  Discard units of the fleet (`discard_units`). Options:

  - `0`: Numbers

  - `1`: Weight

  - `2`: Fraction of numbers

  - `3`: Fraction of weight

- pops:

  Populations summed, either all populations for a regional observation,
  or one for a population-specific observation.

- r:

  Region index of the observation.

- y:

  Year index of the observation.

- seasons:

  Seasons summed, either the observation's season, or every season for a
  yearly total.

- f:

  Fleet index of the observation.

- WAA_disc:

  Weight at age of the discarded fish, the same dimensions as `CAA`
  (default = `WAA_fish`, discarded fish weigh the same as landed fish).
  Only used for a fraction of weight.

## Value

Predicted value (scalar).
