# Use a starting value after checking its shape

Helper function used by every `Setup_Mod_*` function to replace a
parameter's default with a user's starting value. The default has the
shape the model expects, so a starting value of another shape stops
setup with a message naming the parameter.

## Usage

``` r
use_starting_value(default, starting_values, par_name)
```

## Arguments

- default:

  Parameter as built by the setup function.

- starting_values:

  List of user starting values.

- par_name:

  Name of the parameter.

## Value

`starting_values[[par_name]]` when it is given and has the right shape,
otherwise `default`.
