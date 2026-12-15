# Whether an at-age observation error parameter is estimated

The parameter is fixed when no fleet fits the data, or when the
observation error comes from the supplied standard errors only.

## Usage

``` r
at_age_sigma_spec(spec, form, any_used)
```

## Arguments

- spec:

  `"est"` or `"fix"`, as supplied.

- form:

  The `sigma_form` of the data.

- any_used:

  Whether any fleet fits the data.

## Value

`"est"` or `"fix"`.
