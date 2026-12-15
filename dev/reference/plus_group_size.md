# Mean length of the plus group

Treats the plus group as a mix of ages from the plus group age on, with
numbers declining at \\Z = 0.2\\ per year and length increasing linearly
from the curve's value at the plus group age (\\L_n\\) to \\L\_\infty\\
over a second lifetime: \$\$\bar L\_+ = \frac{\sum\_{a=0}^{n} e^{-0.2
a}\\\[L_n + (a/n)(L\_\infty - L_n)\]}{\sum\_{a=0}^{n} e^{-0.2 a}}\$\$
where \\n\\ is the plus group age.

## Usage

``` r
plus_group_size(L_acc, Linf, n_acc)
```

## Arguments

- L_acc:

  Mean length at the plus group age, from the curve.

- Linf:

  Asymptotic length.

- n_acc:

  Plus group age.

## Value

Mean length of the plus group.
