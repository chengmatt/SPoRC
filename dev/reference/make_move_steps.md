# Split each season into movement steps

Builds the steps for `move_steps` in
[`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).
The steps make up the year from 1 January, so everything is worked out
as a fraction of the year, as `seasdur` is. The steps are cut where each
season ends (from the cumulative `seasdur`), so no step spans two
seasons.

## Usage

``` r
make_move_steps(move_steps, seasdur)
```

## Arguments

- move_steps:

  Each step's length in time order, in any unit (only their relative
  lengths matter). A step cut by a season's end leaves two pieces; give
  lengths that end where the season does to avoid a short one (calendar
  months with a season ending a quarter of the way through the year, for
  example, as
  `c(31, 28, 32.25, 28.75, 31, 30, 31, 31, 30, 31, 30, 31)`).

- seasdur:

  Season durations, as fractions of the year.

## Value

Data frame with one row per step, in time order: `step`, `seas`, `start`
and `end` (as fractions of the year), `len` (its proportion of its
season) and `doy` (its middle as a fraction of the year).
