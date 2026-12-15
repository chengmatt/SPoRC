# Solve for the equilibrium plus group

Solves \\(I - T\_+) N\_+ = T\_{n-1} N\_{n-1}\\ for the equilibrium plus
group per recruit, under unfished and fished conditions, using the
matrices from
[`build_plus_group_T`](https://chengmatt.github.io/SPoRC/dev/reference/build_plus_group_T.md).

## Usage

``` r
solve_plus_group(Ts, N_penult_u, N_penult_f, n_regions)
```

## Arguments

- Ts:

  List returned by
  [`build_plus_group_T`](https://chengmatt.github.io/SPoRC/dev/reference/build_plus_group_T.md).

- N_penult_u:

  Unfished numbers per recruit at the penultimate age, at the start of
  the year `[n_regions]`.

- N_penult_f:

  Fished numbers per recruit at the penultimate age, at the start of the
  year `[n_regions]`.

- n_regions:

  Number of regions.

## Value

A list with `unfished` and `fished`, the equilibrium plus group per
recruit `[n_regions]`.
