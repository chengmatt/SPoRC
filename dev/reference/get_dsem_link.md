# Find the series a dsem links and where their cells sit

Helper function used by
[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md).
Each deviation array gives one series per index other than the year, so
`ln_growth_devs` of a two sex model gives one series per population,
region, parameter and sex, and the arrows name the ones to link.

## Usage

``` r
get_dsem_link(input_list, dsem_processes, arrow_text, n_grid_yrs)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- dsem_processes:

  Labels from
  [`dsem_process_table`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_process_table.md)
  to offer.

- arrow_text:

  Arrow lines as one string, with comments removed.

- n_grid_yrs:

  Number of years in the dsem grid.

## Value

List with `offered` (every name the processes could give, with
`offered_label`, `offered_par` and `offered_cell`) and, for the linked
series, `name`, `par`, `label`, `sigma_par`, `penalty_reads_map`,
`grid_row` (the grid rows each array reaches) and `cell` (where each of
those rows sits in the flattened array).
