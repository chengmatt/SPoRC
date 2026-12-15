# Contributing

This document is for anyone making changes to the `SPoRC` code. While
[Architecture](https://chengmatt.github.io/SPoRC/dev/articles/architecture.md)
describes how the code is organized, this page covers how to make a
change, including setup, branching, testing, and what CI checks before a
change is merged.

## Getting set up

`SPoRC` is a standard R package built on
[RTMB](https://github.com/kaskr/RTMB), and there is no compiled code to
build (RTMB traces plain R code at runtime rather than compiling C++).

## Branching

Development happens on `dev-*` branches off `main` (e.g.,
`dev-movement`, `dev-popn-seasons`), which are merged in when ready.
Note that the GitHub Actions workflows (`R-CMD-check`, `test-coverage`,
`pkgdown`) are set up to run on pushes to branches matching this
pattern, so a branch with a different name will not be checked by CI
until a pull request is opened against `main`.

## Making a change

The “Extending the model” section of
[Architecture](https://chengmatt.github.io/SPoRC/dev/articles/architecture.md)
describes where a new process, fleet type, or data source needs to be
added (setup function, objective function, simulation, post-fit outputs,
tests, and vignettes). Two conventions should also be followed:

- Naming indicates the role of a function. `Setup_Mod_*` builds data,
  parameters, and mapping, `Get_*` / `get_*` derives a quantity from
  existing inputs or a fitted model, `do_*` reruns or perturbs a fitted
  model, and `do_*_mapping` builds an RTMB parameter map. New functions
  should use an existing prefix rather than a new one (see the naming
  conventions table in Architecture).
- Calculations that are more than a few lines should be moved out of
  `model_objective.R` into a helper function. The objective function is
  already large, and sections that do complex calculations (population
  projection, observation models, priors and penalties) call a `get_*()`
  helper function that takes the relevant inputs as named arguments and
  returns the result, rather than computing them inline.

## Testing

[Testing](https://chengmatt.github.io/SPoRC/dev/articles/testing.md)
lists every test file, the type of check it makes, what to update when a
part of the package changes, and which tests to run first when a file in
`R/` changes.

Tests are in `tests/testthat/` (`Config/testthat/edition: 3`). The full
set of tests can be run with:

``` r

devtools::test()
```

or a single file while making changes:

``` r

testthat::test_file("tests/testthat/test-model_selectivity.R")
```

or a group of files, since test files use the same prefixes as `R/`:

``` r

testthat::test_dir("tests/testthat", filter = "model_")
```

Note that `filter` is a regular expression matched against the file
path, so the prefix should be used on its own rather than anchored with
`^`.

Most test files are narrow in scope (`test-model_movement.R`,
`test-setup_fishery_fdev.R`, `test-model_selectivity.R`, …), but the
`test-regression_*.R` refits (`test-regression_dusky.R` and the `_sgl`
files) fit a full model to a bundled example dataset and compare the
resulting `obj$rep` values (e.g., `SSB`, `Rec`) against stored reference
values. The `test-regression_*_bridge.R` files instead evaluate a case
study at the original assessment’s estimates without optimizing, and
compare against the quantities that assessment reported. These tests are
the most likely to catch an unintended change in the calculations of
`model_objective.R`, but are also the slowest (the refits each run an
optimization), and running just this subset locally can take several
minutes to tens of minutes. If anything in `model_objective.R` or a
function it calls is changed, at least one of these should be run before
opening a pull request, even if the change is only meant to move code
around, since a mistake in argument order or indexing will not show up
any other way.

For a new feature, add a test for it, and check whether the stored
reference values in the `test-regression_*.R` refits need updating.
These should only change if the feature is expected to change model
output for the bundled example data. If a change that only reorganizes
code changes them, that is a bug in the change, not a test that needs
updating.

## Documentation

Roxygen comments (`RoxygenNote: 7.3.3`) generate both `man/*.Rd` and the
[pkgdown](https://pkgdown.r-lib.org/) reference site. After adding or
changing roxygen comments, run:

``` r

devtools::document()
```

Internal helper functions (not meant to be called directly by users)
should have `@keywords internal` rather than `@export`. New exported
functions also need to be added to the appropriate section of
`reference:` in `_pkgdown.yml`, since pkgdown will not list a function
on the reference index just because it is exported.

Vignettes for users are the lettered `.Rmd` files in `vignettes/`
(`a_model_dimensions.Rmd`, `b_model_parameters.Rmd`, …), which are
grouped under `articles:` in `_pkgdown.yml`. This document and
[Architecture](https://chengmatt.github.io/SPoRC/dev/articles/architecture.md)
are not lettered, and are listed separately under `articles:`, since
they describe the internals of the package rather than how to use it.
