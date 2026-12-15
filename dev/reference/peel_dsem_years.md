# Shorten a dsem to fewer grid years

Helper function used in a retrospective peel. The arrows do not change,
but the cells they land on do, so a linked series' cells are rebuilt
from where that series sits rather than trimmed.

## Usage

``` r
peel_dsem_years(data, parameters, mapping, n_grid_yrs)
```

## Arguments

- data:

  List of data with the dsem fields.

- parameters:

  Parameter list, with its deviation arrays already peeled.

- mapping:

  Map list.

- n_grid_yrs:

  Number of grid years to keep.

## Value

List with the peeled `data`, `parameters` and `mapping`.
