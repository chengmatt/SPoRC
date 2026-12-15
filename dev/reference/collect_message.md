# Add a message to the setup messages

Helper function that pastes its arguments into one string and adds it to
`messages_list`, which the setup functions print at the end when
`verbose` is on.

## Usage

``` r
collect_message(...)
```

## Arguments

- ...:

  Character strings, pasted with `sep = ""`.

## Value

The updated `messages_list`, invisibly.
