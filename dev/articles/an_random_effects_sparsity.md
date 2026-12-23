# Random Effects and Sparsity

## Overview

When deviations are treated as random effects,
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
needs the Hessian of those random effects every time the likelihood is
evaluated. If most of the Hessian is zero (sparse), the model is quick,
even with thousands of random effects. If it is filled (dense), the
model slows down quickly as random effects are added.

The purpose of this vignette is to describe which random effects in
`SPoRC` are sparse, which are dense, and which options can be changed
when a model is slow.

## Why some random effects are dense

Let $`u_i`$ and $`u_j`$ be two random effects. The entry of the Hessian
for this pair is

``` math
H_{i,j} = \frac{\partial^2\, \text{jnLL}}{\partial u_i\, \partial u_j}
```

where $`\text{jnLL}`$ is the joint negative log likelihood (the sum of
all data likelihoods, penalties, and priors). In words, if $`u_j`$ is
nudged, does the best value of $`u_i`$ change? This only happens when
both affect the same observation or penalty. If they never do, the entry
is zero.

As an example, consider a population with one age, no recruitment, and a
survey index:

``` math
N_{y+1} = N_y \exp(-M - F_y), \quad \hat{I}_y = q_y N_y
```

where $`N_y`$ is numbers in year $`y`$, $`M`$ is natural mortality,
$`F_y`$ is fishing mortality, $`\hat{I}_y`$ is the predicted index, and
$`q_y`$ is catchability. Below, x is an entry that is filled and a dot
is zero.

Catchability deviations are sparse. With $`q_y = q \exp(\epsilon_y)`$,
where $`\epsilon_y`$ are independent deviations, the index in year $`y`$
only depends on $`\epsilon_y`$. Changing catchability in year 1 does not
say anything about catchability in year 3:

``` math
\mathbf{H} = \begin{bmatrix} x & \cdot & \cdot \\ \cdot & x & \cdot \\ \cdot & \cdot & x \end{bmatrix}
```

Fishing mortality deviations are dense. With
$`F_y = \bar{F} \exp(\epsilon_y)`$, where $`\bar{F}`$ is mean fishing
mortality, numbers in year 4 are:

``` math
N_4 = N_1 \exp(-3M - F_1 - F_2 - F_3)
```

The index in year 4 depends on all three deviations. If fishing
mortality in year 1 is higher, fewer fish are left in year 4, and
fishing mortality in years 2 and 3 has to be lower to fit the same
index. Thus, every pair is linked:

``` math
\mathbf{H} = \begin{bmatrix} x & x & x \\ x & x & x \\ x & x & x \end{bmatrix}
```

This applies to anything that changes numbers-at-age (e.g., recruitment
and movement), because the population remembers it in later years.

Numbers as random effects are sparse. Instead of computing numbers from
all of the previous years, they can be random effects themselves, with
process error around the same equation:

``` math
\ln N_{y+1} \sim \text{Normal}(\ln N_y - M - F_y,\ \sigma^{\text{NAA}})
```

where $`\sigma^{\text{NAA}}`$ is the process error standard deviation.
The index in year 4 now only depends on $`\ln N_4`$, and each process
error term only links two neighboring years. In other words, once we
know how many fish there are in year 3, it no longer matters how they
got there. For $`\ln N_2`$, $`\ln N_3`$, and $`\ln N_4`$, only years 2
and 4 are not linked:

``` math
\mathbf{H} = \begin{bmatrix} x & x & \cdot \\ x & x & x \\ \cdot & x & x \end{bmatrix}
```

The fishing mortality deviations are also no longer linked to each
other, since $`F_y`$ is only in the terms for years $`y`$ and $`y + 1`$.
With more years, nearly all of the Hessian is zero. The same patterns
can be seen in `SPoRC`:

![Hessian of the random effects for four processes, without (top) and
with (bottom) process error on numbers-at-age. Filled entries are in
blue.](figures/an_re_sparsity.png)

Hessian of the random effects for four processes, without (top) and with
(bottom) process error on numbers-at-age. Filled entries are in blue.

## Which random effects are sparse

| Random effect | Sparse by itself? | Sparse with numbers-at-age process error? |
|----|----|----|
| Recruitment | No | Yes |
| Fishing mortality and discard mortality | No | Yes |
| Fishery selectivity | No | Yes, but see below for 2DAR1 and 3D GMRF |
| Movement | No | Yes |
| Survey selectivity | Yes, but see below for 2DAR1 and 3D GMRF | Yes, with the same exception |
| Catchability | Yes | Yes |
| Growth, `growth_tv_type = "curve"` or `growth_semipar` | Yes, unless growth also changes numbers-at-age (e.g., length-based fishery selectivity) | Yes |
| Growth, `growth_tv_type = "cohort"` | No | No |

## Making a model sparse

### Numbers-at-age process error

Process error on numbers-at-age is turned on with `NAA_re`, and
`"ln_NAA"` is then added to the random effects:

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  ..., # other biological inputs
  NAA_re = "iid"
)

model <- fit_model(
  data = input_list$data,
  parameters = input_list$par,
  mapping = input_list$map,
  random = c("ln_RecDevs", "ln_NAA")
)
```

Note that this is a different model, since survival now has process
error. It also adds a random effect for every age and year. Thus, it is
mainly useful when there are already many random effects (e.g.,
selectivity deviations by age and year). For recruitment deviations
alone, the dense Hessian is small, and the model is generally faster
without it.

### 2DAR1 and 3D GMRF selectivity

By default, these forms are divided by their mean over all years and
ages:

``` math
s_{y,a} = \frac{s^{\ast}_{y,a}}{\frac{1}{n_\text{yrs}\, n_\text{ages}} \sum_{y'} \sum_{a'} s^{\ast}_{y',a'}}
```

where $`s_{y,a}`$ is selectivity in year $`y`$ at age $`a`$,
$`s^{\ast}_{y,a}`$ is selectivity before it is divided by the mean,
$`n_\text{yrs}`$ and $`n_\text{ages}`$ are the number of years and ages,
and $`y'`$ and $`a'`$ are the years and ages summed over. Every
deviation is in the mean, so changing selectivity in year 1 slightly
changes selectivity in all other years, and every year is linked. This
can be turned off for each fleet:

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  ..., # other survey selectivity and catchability inputs
  cont_tv_srv_sel = "2dar1_Fleet_1",
  srv_sel_mean_std = "none"
)
```

For fisheries, the argument is `fish_sel_mean_std`, and numbers-at-age
process error is also needed for the Hessian to be sparse. The mean of
selectivity is then absorbed by catchability or fishing mortality, so
these should be estimated.

### Other options that link every year

These make the Hessian dense, or partially dense, even with
numbers-at-age process error:

| Option | Alternative |
|----|----|
| Analytic catchability (`srv_q_type` or `fish_q_type` of `"geo"` or `"arith"`) | `"est"` |
| Growth by cohort (`growth_tv_type = "cohort"`) | `growth_tv_type = "curve"`, or `growth_semipar = "3dcond"` |
| Survey index with a covariance matrix over years (`SrvIdx_LikeType = "mvn"`) | `"lognormal"` |
| Non-parametric selectivity of the form `"nonpar"` | `"nonparlog"` or `"nonparfree"` |
| Stock-recruit function with mature fish at age one | Age-one maturity of zero, if appropriate |
| Stock-recruit function with growth deviations in the first year | Start the deviations in the second year (`growth_tv_years`) |

## Checking a model

The Hessian can be checked without fitting the model:

``` r

model <- fit_model(
  data = input_list$data,
  parameters = input_list$par,
  mapping = input_list$map,
  random = c("ln_RecDevs", "ln_NAA"),
  do_optim = FALSE
)

H <- model$env$spHess(model$env$par, random = TRUE)
H@x[] <- 1 # only which entries are filled matters, not their values
Matrix::nnzero(H) / length(H) # proportion of the Hessian that is filled
Matrix::image(H) # plot the filled entries
```

A proportion close to one is dense. With fewer than about a hundred
random effects, a dense Hessian is likely not the reason a model is
slow.
