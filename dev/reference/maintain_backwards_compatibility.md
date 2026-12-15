# Fill in defaults for input lists from older versions of SPoRC

Helper function that adds any data or parameters the current
`SPoRC_rtmb` expects but an older input list does not have, so those
lists evaluate as before. Values are only added when missing.

## Usage

``` r
maintain_backwards_compatibility(env = parent.frame())
```

## Arguments

- env:

  Environment with the unpacked data and parameters, the `SPoRC_rtmb`
  frame after
  [`RTMB::getAll`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html)
  (default =
  [`parent.frame()`](https://rdrr.io/r/base/sys.parent.html)).

## Value

`NULL`, invisibly.
