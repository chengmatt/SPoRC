# Map the movement mean parameters

Helper function used by
[`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
to build the maps for `move_pars` (unstructured movement),
`log_move_diffusion_pars` and `move_preference_pars` (CTMC movement).
Under unstructured movement, cells in the same combination of blocks
share a parameter and the CTMC parameters are mapped off, while under
CTMC movement `move_pars` is mapped off.

## Usage

``` r
do_move_pars_mapping(
  input_list,
  Movement_popblk_spec,
  Movement_ageblk_spec,
  Movement_yearblk_spec,
  Movement_sexblk_spec,
  Movement_seasblk_spec,
  use_fixed_movement
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- Movement_popblk_spec:

  Population blocks, `"constant"` or a list of population indices.

- Movement_ageblk_spec:

  Age blocks, `"constant"` or a list of age indices.

- Movement_yearblk_spec:

  Year blocks, `"constant"` or a list of year indices.

- Movement_sexblk_spec:

  Sex blocks, `"constant"` or a list of sex indices.

- Movement_seasblk_spec:

  Season blocks, `"constant"` or a list of season indices.

- use_fixed_movement:

  Whether movement is fixed (`1`), in which case every `move_pars` is
  mapped off, or estimated (`0`).

## Value

Updated `input_list` with the maps of `move_pars`,
`log_move_diffusion_pars` and `move_preference_pars`.
