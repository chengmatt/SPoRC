# Grow mean length forward by a fraction of a year

Returns the mean length after an elapsed time \\e\\ from a current mean
length \\L\\, along the Richards curve (von Bertalanffy when `rho = 1`):
\$\$L(t + e)^\rho = L\_\infty^\rho + (L^\rho - L\_\infty^\rho) e^{-K
e}\$\$ For a length on the curve, this gives the curve's value \\e\\
later, so splitting a year into seasons does not change mean length.

## Usage

``` r
grow_increment(L, e, K, Linf, rho = 1)
```

## Arguments

- L:

  Mean length at the start.

- e:

  Elapsed time, in years.

- K:

  Growth rate.

- Linf:

  Asymptotic length.

- rho:

  Richards coefficient (default = `1`, von Bertalanffy).

## Value

Mean length after the elapsed time.
