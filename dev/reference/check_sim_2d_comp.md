# Check that a 2d logistic normal composition is joint by sex

Helper function that stops operating model setup when a 2d logistic
normal composition is not joint across sexes, since the 2d form
correlates bins within and across sexes. The estimation model refuses
the same pairing.

## Usage

``` r
check_sim_2d_comp(comp_like, comp_type, like_name, type_name)
```

## Arguments

- comp_like:

  Likelihood code of each fleet, where `4` and `7` are the 2d forms.

- comp_type:

  Composition type by year and fleet, or by fleet.

- like_name:

  Name of the likelihood argument, for the message.

- type_name:

  Name of the composition type argument, for the message.

## Value

`NULL`, invisibly.
