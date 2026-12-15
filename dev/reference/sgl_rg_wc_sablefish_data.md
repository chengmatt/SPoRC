# West Coast sablefish data for single region case study

A data list containing inputs for the 2025 West Coast sablefish case
study (dimensions, biologicals, catch, four survey indices, a
recruitment index, and sexed and unsexed compositions), together with
the assessment's selectivity parameters and time blocks, maximum
likelihood estimates, and derived quantities and likelihood components
used to check the bridge.

## Usage

``` r
sgl_rg_wc_sablefish_data
```

## Format

A list with model inputs at the top level, `sel_fish`, `sel_srv` and
`sel_male` (the assessment's double normal selectivity parameters, which
of them are estimated, and which blocks share one), `mle` (the
assessment's maximum likelihood estimates, read from its parameter file
at twelve significant digits), and `ss3` (derived quantities and
likelihood components for bridge comparison)

## Source

2025 Pacific Fishery Management Council West Coast Sablefish Assessment
