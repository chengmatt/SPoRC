# Map steepness parameters

Builds the map for `steepness_h` `[n_pop x n_regions]` under a
Beverton-Holt or Ricker stock-recruitment relationship. All values are
turned off under `rec_model = "mean_rec"` unless `sr_penalty` is used.

## Usage

``` r
do_h_mapping(input_list, h_spec, rec_dd)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- h_spec:

  How `steepness_h` is estimated. Options:

  - `NULL`: Estimated by population when `n_pop > 1`, or by region when
    `n_pop = 1`

  - `"est_shared_r"`: One value per population, shared across regions

  - `"est_shared_pop_r"`: One value shared across populations and
    regions

  - `"fix"`: All values fixed

  `NULL` is not allowed under `rec_dd = "global"`.

- rec_dd:

  Recruitment density dependence from
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

## Value

Updated `input_list` with `$map$steepness_h`.
