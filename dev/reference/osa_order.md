# Put an OSA observation into the order it is predicted in

[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
predicts observations in the order of its `ord` attribute, and the
conditional densities below are only correct in that order (RTMB's
`dmultinom` OSA method and WHAM apply the same reordering). With the
ascending subset from
[`osa_keep_subset`](https://chengmatt.github.io/SPoRC/dev/reference/osa_keep_subset.md)
the two orders already agree, so this only matters for a `subset`
supplied by the user.

## Usage

``` r
osa_order(xobs, n)
```

## Arguments

- xobs:

  An `"osa"` object or plain numeric vector.

- n:

  Length of the observation vector.

## Value

Integer ordering, which is `1:n` when there is nothing to reorder.
