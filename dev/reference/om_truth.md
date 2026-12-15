# True value of a reported quantity or parameter for one replicate

Uses the operating model's value where it holds the quantity under the
same name, with replicates in the last dimension, so each replicate is
compared with what it was simulated from. Otherwise the fit's value is
used. If the fit's array is longer along one dimension (e.g., a
projection year), the operating model fills the leading part and the fit
the rest. If the operating model's is longer, it is cut to the fit's
length.

## Usage

``` r
om_truth(om_arr, fit_arr, sim, n_sims)
```

## Arguments

- om_arr:

  Operating model array, or `NULL`.

- fit_arr:

  Value from the fit, or the replicate's draw under a joint self-test.

- sim:

  Replicate index.

- n_sims:

  Number of replicates, which must be the last dimension of `om_arr`.

## Value

`fit_arr` with the operating model's values filled in.
