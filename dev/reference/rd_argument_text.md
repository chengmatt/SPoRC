# Read argument descriptions from a help page

Reads the arguments section of a function's Rd page. An item that
documents several arguments at once (e.g., `"a,b,c"`) gives the same
text to each argument.

## Usage

``` r
rd_argument_text(topic, db)
```

## Arguments

- topic:

  Function name.

- db:

  Rd database, from [`Rd_db`](https://rdrr.io/r/tools/Rdutils.html).

## Value

Named character vector of descriptions, empty when the topic is not
found.
