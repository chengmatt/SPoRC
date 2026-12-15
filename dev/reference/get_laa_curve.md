# Mean length at age and its spread

Von Bertalanffy growth in the Schnute form, with `L1` the mean length at
age `A1`, `L2` the mean length at age `A2` and `K` the growth rate.
Below `A1`, growth is linear from `L0` at age zero, and a Richards
coefficient (`rho`) other than one applies the same form to lengths
raised to that power. The CV is `CV1` below `A1` and `CV2` at and above
`A2_cv`, and is interpolated in between.

## Usage

``` r
get_laa_curve(
  x,
  L0,
  L1,
  L2,
  K,
  CV1,
  CV2,
  A1,
  A2,
  cv_type = 0,
  sd_type = 0,
  A2_cv = NULL,
  rho = 1,
  cv_ref = NULL,
  L2_asymptote = 0
)
```

## Arguments

- x:

  Ages (can be non-integer).

- L0:

  Length at age zero.

- L1:

  Mean length at age `A1`, natural scale.

- L2:

  Mean length at age `A2` (or \\L\_\infty\\ when `L2_asymptote = 1`),
  natural scale.

- K:

  Growth rate, natural scale.

- CV1:

  CV (or standard deviation, see `sd_type`) of length at young ages,
  natural scale.

- CV2:

  CV (or standard deviation) of length at old ages, natural scale.

- A1:

  Reference age for `L1`.

- A2:

  Reference age for `L2`. When `L2_asymptote = 1`,
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
  sets this to the plus group age, and it only bounds the CV
  interpolation.

- cv_type:

  How the CV is interpolated between `A1` and `A2_cv` (default = `0`).
  `0` interpolates on length and `1` on age.

- sd_type:

  How `CV1` and `CV2` are read (default = `0`). `0` reads them as CVs
  (the standard deviation is the CV times mean length) and `1` as
  standard deviations.

- A2_cv:

  Age at and above which `CV2` applies (default = `NULL`, which uses
  `A2`).

- rho:

  Richards coefficient, natural scale (default = `1`, von Bertalanffy).

- cv_ref:

  CV at each element of `x`, used in place of the CV from this curve
  (default = `NULL`). Used to keep the spread at age of a reference year
  while the mean changes under time-varying growth.

- L2_asymptote:

  Whether `L2` is the asymptote (default = `0`). `0` solves
  \\L\_\infty\\ from `L1` and `L2` at their reference ages, while `1`
  reads `L2` as \\L\_\infty\\. Set by `growth_A2 = "Linf"` in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

## Value

A list with `L` (mean length), `sd` (standard deviation of length),
`Linf` and `cv`.
