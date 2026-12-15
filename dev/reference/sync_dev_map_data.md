# Update the copies of parameter maps kept in the data list

Several deviation penalties read a copy of their parameter map stored in
the data list as `map_<par>`. This rebuilds those copies from the
current maps, so maps edited by hand after setup are used by the
penalties. Copies without a matching map are left as they are.

## Usage

``` r
sync_dev_map_data(data, mapping)
```

## Arguments

- data:

  Model data list.

- mapping:

  Named list of parameter maps.

## Value

Updated `data`.
