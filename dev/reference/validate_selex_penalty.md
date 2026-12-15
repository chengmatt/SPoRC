# Check a selectivity parameter penalty table

Helper function that checks the table read by
[`get_selex_fixed_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_fixed_penalty.md),
and turns its `par` column into a list so a row can name one parameter
or several.

## Usage

``` r
validate_selex_penalty(selex_penalty, use_flag, what)
```

## Arguments

- selex_penalty:

  Data frame with columns `region`, `fleet`, `block`, `sex`, `par` and
  `wt`, or `NULL`.

- use_flag:

  Whether the penalty is used, where `0` returns the table unchecked.

- what:

  Name used in error messages.

## Value

The checked table with `par` as a list column, or the input when
`use_flag = 0`.
