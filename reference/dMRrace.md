# A Multi-Response Race Between Accumulators of Your Own

Density of a multi-response race for any accumulator, given the density
and the distribution function of its finishing time.
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
and
[`dMRLBA()`](https://kiante-fernandez.github.io/mrssm/reference/MRLBA.md)
are this race with the accumulators of rtdists; use `dMRrace` to build a
model whose accumulator they do not have.

## Usage

``` r
dMRrace(
  rt,
  response,
  pdf,
  cdf,
  A,
  b,
  t0,
  ...,
  st0 = 0,
  reset = NULL,
  deadline = NA,
  per_selection = FALSE,
  silent = FALSE
)
```

## Arguments

- rt:

  matrix of RTs with one row per trial and one column per selection, in
  the order of the selections. A vector is taken as one selection per
  trial. Or for convenience also a `data.frame` with columns `rt_1`,
  `rt_2`, ... and `response_1`, `response_2`, ... (such as returned from
  `rMRRDM`), or with columns `rt` and `response` (such as returned from
  [`rtdists::rRDM()`](https://rdrr.io/pkg/rtdists/man/RDM.html)). A
  selection that was not made is `NA`, as are the selections after it
  (see Details).

- response:

  integer matrix with the dimensions of `rt`: the accumulator selected
  at each RT. Cannot contain values larger than the number of
  accumulators, and an accumulator can be selected only once in a trial.
  First response/accumulator must receive value 1, second 2, and so
  forth. `NA` where `rt` is. Ignored if `rt` is a `data.frame`.

- pdf, cdf:

  functions that give the density and the distribution function of the
  finishing time of one accumulator. Each is called as
  `pdf(rt, A = , b = , t0 = , ...)`, with the parameters passed by name
  and one value of each parameter for each element of `rt`, and needs to
  return one value for each element of `rt`. `cdf` is the probability
  that the accumulator has finished by `rt`, so it can stay below 1 for
  an accumulator that may never finish.

- A, b, t0:

  start point interval, threshold and non-decision time, as in
  [`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md).
  They are passed on to `pdf` and `cdf`, which decide what they mean;
  `reset` uses them as described in Details.

- ...:

  the other parameters of the accumulator, *named*. At least one is
  needed. They are given like drift rates: a numeric vector with one
  value per accumulator, or a `list` with one element per accumulator,
  each a vector of trialwise values. With `reset`, an element of the
  list can also be a matrix with one row per trial (or one row, for all
  trials) and one column per selection.

- st0:

  variability of non-decision time, such that `t0` is uniformly
  distributed between `t0` and `t0` + `st0`. Default is 0. Can be
  trialwise, and will be recycled to the number of trials. The same
  non-decision time is added to all RTs of a trial.

- reset:

  evidence to which the accumulators that are still racing are set after
  each selection: 0 for a full reset, or any other value below `b`.
  Given in the same way as `b`. Default is `NULL`: the accumulators are
  not reset and keep the evidence they have.

- deadline:

  time (in seconds, on the scale of `rt`) at which a trial with fewer
  selections than `rt` has columns was stopped. One value, or one value
  per trial. Default is `NA`: such a trial ended with its last
  selection. See Details.

- per_selection:

  logical. With `reset`, should the density of each selection be
  returned in place of their product? Default is `FALSE`.

- silent:

  logical. Should the number of accumulators used be suppressed? Default
  is `FALSE` which prints the number of accumulators.

## Value

The density of each trial (a vector with one element per row of `rt`).
With `per_selection = TRUE`, a matrix with one row per trial and one
column per selection, whose rows multiply to that density: the density
of each selection, the probability that no accumulator finished by the
deadline in the column after the last selection of a trial that the
deadline stopped, and `NA` for the selections a trial does not have.

## Details

Without `reset`, the density of a trial is the product of `pdf` of the
selected accumulators at their RTs and of `1 - cdf` of the other
accumulators at the time the trial stopped (Equation 8 in the section
"The likelihood" of
[MRRDM](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)).
This is right only for accumulators that are independent and that a
selection leaves unchanged.

With `reset`, each selection is a new race that starts when the one
before ends. For the first race `pdf` and `cdf` are called with the RT
and the parameters as given. For every later race they are called with
the time since the selection before, `A = 0`, `b = b - reset` and
`t0 = 0`, and with the other parameters as given, so an accumulator
needs to treat `b` as the distance it has to travel. A parameter given
as a matrix has one column per selection, which is how the parameters of
a race can depend on the selections made before it: compute them from
`response` and `rt`.

With `per_selection = TRUE` the density of each race is returned
separately, for models that change it before multiplying (a mixture with
a contaminant process at each selection, for example).

`st0`, `deadline` and selections that were not made (`NA`) are as in
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md),
and so are gradients by automatic differentiation: `pdf` and `cdf` then
need to be functions that RTMB can record, and with `st0` the average
assumes that no accumulator finishes before `t0`. With
`per_selection = TRUE` the selections a trial does not have are then 1,
not `NA`.

## See also

[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
and
[`dMRLBA()`](https://kiante-fernandez.github.io/mrssm/reference/MRLBA.md).
`drift_fun` of
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
is the way to drift rates that depend on the selections made so far when
the accumulators are diffusions, and it simulates as well.

## Examples

``` r
## with positive drift rates, the MR-RDM is this race with the accumulator
## of rtdists
rt1 <- rMRRDM(100, k = 2, A = 0.5, b = 1, t0 = 0.3, v = c(2.4, 1.6, 1.2))
#> Results based on 3 accumulators/drift rates.
all.equal(
  dMRrace(rt1, pdf = rtdists::dwald, cdf = rtdists::pwald, A = 0.5, b = 1,
          t0 = 0.3, v = c(2.4, 1.6, 1.2), silent = TRUE),
  dMRRDM(rt1, A = 0.5, b = 1, t0 = 0.3, v = c(2.4, 1.6, 1.2),
         silent = TRUE)
)
#> [1] TRUE

## an accumulator of your own: a diffusion from 0 to b whose drift rate is
## normal with mean v and standard deviation eta, drawn anew for each race
d_acc <- function(rt, A, b, t0, v, eta) {
  t <- pmax(rt - t0, 0)
  k <- 1 + eta^2 * t
  ifelse(t > 0, b / sqrt(2 * pi * t^3 * k) *
           exp(-(b - v * t)^2 / (2 * t * k)), 0)
}
p_acc <- function(rt, A, b, t0, v, eta) {
  t <- pmax(rt - t0, 0)
  sk <- sqrt(t * (1 + eta^2 * t))
  ifelse(t > 0, pnorm((v * t - b) / sk) +
           exp(2 * b * v + 2 * (b * eta)^2) *
           pnorm(-((v + 2 * b * eta^2) * t + b) / sk), 0)
}

# three trials with up to three selections among four accumulators; every
# selection is a new race from 0, and each trial stopped after 10 s
rt <- rbind(c(0.9, 1.7, 3.1), c(1.2, 2.0, NA), c(0.8, NA, NA))
response <- rbind(c(2, 1, 4), c(1, 3, NA), c(3, NA, NA))
# the drift rate of an accumulator in each race (trials x selections)
v <- list(matrix(c(1.5, 1.2, 0.9), 1), matrix(c(1.2, 1.0, 0.8), 1),
          matrix(c(0.9, 0.8, 0.7), 1), matrix(c(0.6, 0.6, 0.6), 1))
dMRrace(rt, response, pdf = d_acc, cdf = p_acc, A = 0, b = 1.2, t0 = 0.2,
        v = v, eta = 0.5, reset = 0, deadline = 10, silent = TRUE)
#> [1] 2.990714e-03 5.156880e-05 7.077832e-06

# the density of each race, mixed with a 1% chance of a random selection
# at a random time
races <- dMRrace(rt, response, pdf = d_acc, cdf = p_acc, A = 0, b = 1.2,
                 t0 = 0.2, v = v, eta = 0.5, reset = 0, per_selection = TRUE,
                 silent = TRUE)
racing <- matrix(4:2, 3, 3, byrow = TRUE)
0.99 * races + 0.01 / (racing * 10)
#>            [,1]      [,2]       [,3]
#> [1,] 0.13264407 0.2255416 0.09782568
#> [2,] 0.03977437 0.1770456         NA
#> [3,] 0.16728595        NA         NA
```
