# Calculate selectivity

Computes selectivity at age or length for one region, year and sex,
under any of the parametric, semi-parametric and non-parametric forms,
with or without time variation. The equations are in the model equations
vignette.

## Usage

``` r
Get_Selex(
  Selex_Model,
  TimeVary_Model,
  pars,
  ln_seldevs,
  Region,
  Year,
  Bin,
  Sex,
  Wbin_bicubic = NULL,
  Wyr_bicubic = NULL,
  n_bin_nodes_bicubic = NULL,
  n_yr_nodes_bicubic = NULL,
  bin_devs = NULL,
  bin_dev_bins = NULL,
  sel_norm_bins = NULL,
  n_sel_bins = NULL,
  apical = 1,
  dbnrml_raw = c(0, 0),
  dbnrml_startbin = 1,
  devs_additive = NULL
)
```

## Arguments

- Selex_Model:

  Selectivity form, as an integer code:

  - `"logist1"` (`0`): Logistic with b50 and slope

  - `"gamma"` (`1`): Gamma dome with bin at peak and curvature

  - `"exponential"` (`2`): Power function, \\1/\text{bin}^{p}\\

  - `"logist2"` (`3`): Logistic with b50 and b95

  - `"dbnrml"` (`4`): Double normal with a plateau (six parameters)

  - `"nonpar"` (`5`): Non-parametric on the logit scale, standardized
    over years and bins together

  - `"asymplogist1"` (`6`): Logistic with b50 and slope, scaled by an
    asymptote \\\alpha \in (0,1)\\

  - `"asymplogist2"` (`7`): Logistic with b50 and b95, scaled by an
    asymptote \\\alpha \in (0,1)\\

  - `"bicubic"` (`8`): Bicubic spline over a grid of bin and year nodes,
    with no parameter deviations (`TimeVary_Model` 1 or 2)

  - `"nonparlog"` (`9`): Non-parametric on the log scale, with each year
    standardized to a mean of one over `sel_norm_bins`

  - `"nonparfree"` (`10`): Non-parametric on the log scale, not
    standardized

  - `"desclogist1"` (`11`): Descending logistic with b50 and slope

  - `"dbllogist1"` (`12`): Double logistic, an ascending logistic times
    a descending one (not rescaled to peak at one)

- TimeVary_Model:

  Time variation, as an integer code:

  - `"none"` (`0`): None

  - `"iid"` (`1`): iid deviations on the parameters

  - `"rw"` (`2`): Random walk deviations on the parameters

  - `"3dmarg"` (`3`): 3D GMRF deviations (marginal variance) at each bin

  - `"3dcond"` (`4`): 3D GMRF deviations (conditional variance) at each
    bin

  - `"2dar1"` (`5`): Separable 2D AR(1) deviations at each bin

- pars:

  Selectivity parameters on the transformed scale, in the order each
  form takes:

  - `0` and `11`: `c(ln_b50, ln_slope)`

  - `1`: `c(ln_bmax, ln_delta)`

  - `2`: `c(ln_power)`

  - `3`: `c(ln_b50, ln_b95)`

  - `4`: `c(p1, ..., p6)`, where `p1` is the bin the plateau starts at
    (on the bin scale), and `p5` and `p6` give the selectivity at the
    first and last bins

  - `5`: One logit value per bin

  - `6`: `c(logit_alpha, ln_b50, ln_k)`

  - `7`: `c(logit_alpha, ln_b50, ln_b95)`

  - `8`: The grid of bin and year nodes, filled by column into an
    `n_yr_nodes` by `n_bin_nodes` matrix

  - `9` and `10`: One log value per bin

  - `12`: `c(ln_b50_asc, ln_slope_asc, ln_b50_desc, ln_slope_desc)`

- ln_seldevs:

  Log-scale deviations
  `[n_regions x n_years x n_parameters_or_bins x n_sexes x 1]`. Under
  `TimeVary_Model` 1 and 2 they apply to the parameters (after
  exponentiating), and under 3 to 5 they multiply the curve at each bin.
  Under `Selex_Model` 5, 9 and 10 they are added to the logit or log
  values at each bin.

- Region:

  Region index.

- Year:

  Year index (absolute), also the row of `Wyr_bicubic` used under
  `Selex_Model = 8`.

- Bin:

  Bins (ages or lengths).

- Sex:

  Sex index.

- Wbin_bicubic:

  Natural cubic spline weights `[length(Bin) x n_bin_nodes]` from
  [`Get_Natural_Cubic_Spline_Weights`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Natural_Cubic_Spline_Weights.md),
  which map the bin nodes to `Bin` (default = `NULL`). Only used under
  `Selex_Model = 8`.

- Wyr_bicubic:

  Spline weights `[n_yrs_total x n_yr_nodes]`, which map the year nodes
  to each model year (default = `NULL`). Only used under
  `Selex_Model = 8`. A single column of ones gives a spline over bins
  only.

- n_bin_nodes_bicubic, n_yr_nodes_bicubic:

  Number of bin and year nodes for this fleet and block (default =
  `NULL`, the number of columns of `Wbin_bicubic` and `Wyr_bicubic`).
  Needed when the weight matrices are padded with zeros because another
  block shares the array.

- bin_devs:

  Log-scale deviations `[n_regions x n_years x n_bins x n_sexes x 1]`
  used for the bins in `bin_dev_bins` (default = `NULL`).

- bin_dev_bins:

  Bins whose selectivity is `exp(bin_devs)` rather than the functional
  form (default = `NULL`, none). Applied last, after any
  standardization.

- sel_norm_bins:

  Bins averaged over when standardizing under `Selex_Model = 9` (default
  = `NULL`, all bins).

- n_sel_bins:

  Bin beyond which selectivity is kept at that bin's value (default =
  `NULL`, none, as is `0`). Applied after the form and its parameter
  deviations, and before the bin-level deviations and `bin_dev_bins`.
  Not used under `Selex_Model = 8`.

- apical:

  Height the double normal builds up to and plateaus at (default = `1`).
  A sex with an apical offset passes `exp(ln_*sel_sex_scale)` here,
  which leaves the first and last bins in place. Only used under
  `Selex_Model = 4`.

- dbnrml_raw:

  Whether the double normal's ascending and descending limbs are left as
  raw Gaussians built up to `apical`, rather than anchored to `p5` and
  `p6` at the first and last bins, as 0 or 1 for each limb (default =
  `c(0, 0)`).

- dbnrml_startbin:

  Bin the double normal's ascending limb is anchored at (default = `1`,
  the first bin). With a later bin, `p5` is the selectivity at that bin
  and each bin \\b\\ below it takes \\(b / b\_{start})^2\\ times that
  value.

- devs_additive:

  Whether each parameter's deviation is added (`TRUE`, `par + dev`) or
  multiplied (`FALSE`, `par * exp(dev)`), one per parameter in the order
  of `pars` (default = `NULL`, all multiplied). Only used under
  `TimeVary_Model` 1 and 2.

## Value

Selectivity at `Bin` on the natural scale. Any standardization across
years is done in
[`Get_Selex_Array`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md).
