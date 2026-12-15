# Gates on a linked recruitment series

Helper functions read by both the objective and the operating model, so
the two cannot decide differently. `dsem_rec_margvar_on` says the
arrows' marginal variance stands in for an iid recruitment penalty
(which the initial age deviations use), and `dsem_rec_correction_on`
says the lognormal correction is also applied. The bias ramp has no part
in either, since a linked deviation is a random effect that takes the
whole correction or none.

## Usage

``` r
dsem_rec_margvar_on(rec_linked, RecDevs_model)

dsem_rec_correction_on(
  rec_linked,
  RecDevs_model,
  RecDevs_pen_center,
  bias_correct_pe
)
```

## Arguments

- rec_linked:

  Whether any series is linked to `ln_RecDevs`.

- RecDevs_model:

  Form of the recruitment deviations, `1` for iid (a declared dsem
  stores `1`).

- RecDevs_pen_center:

  `1` when the penalty is centered on the deviations' own mean, which
  leaves nothing to correct.

- bias_correct_pe:

  `0` for no correction.

## Value

`TRUE` when the gate is open.
