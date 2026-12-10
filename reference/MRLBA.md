# The Multi-Response Linear Ballistic Accumulator (MR-LBA)

Density and random generation functions for the multi-response LBA
model, in which `k` of the response alternatives are selected in order
and each selection has a response time. The arguments are those of the
LBA in rtdists (see
[`rtdists::dLBA()`](https://rdrr.io/pkg/rtdists/man/LBA.html)).

## Usage

``` r
dMRLBA(
  rt,
  response,
  A,
  b,
  t0,
  ...,
  st0 = 0,
  reset = NULL,
  deadline = NA,
  distribution = c("norm", "gamma", "frechet", "lnorm"),
  args.dist = list(),
  silent = FALSE
)

rMRLBA(
  n,
  k,
  A,
  b,
  t0,
  ...,
  st0 = 0,
  reset = NULL,
  distribution = c("norm", "gamma", "frechet", "lnorm"),
  args.dist = list(),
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

- A:

  start point interval or evidence in accumulator before beginning of
  decision process. Start point varies from trial to trial in the
  interval \[0, `A`\] (uniform distribution).

- b:

  response threshold. (`b` - `A`/2) is a measure of "response caution".

- t0:

  non-decision time or response time constant (in seconds). One value,
  or one value per trial. A trial has one non-decision time, which is
  added once to all of its RTs.

- ...:

  two *named* drift rate parameters depending on `distribution` (e.g.,
  `mean_v` and `sd_v` for `distribution == "norm"`). The parameters can
  either be given as a numeric vector or a list. If a numeric vector is
  passed each element of the vector corresponds to one accumulator. If a
  list is passed each list element corresponds to one accumulator,
  allowing trialwise drift rates. See Details.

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

- distribution:

  character specifying the distribution of the drift rate of a single
  accumulator. Possible values are
  `c("norm", "gamma", "frechet", "lnorm")`, default is `"norm"`.

- args.dist:

  list of optional further arguments to the distribution functions
  (i.e., `posdrift` or `robust` for `distribution == "norm"`, see
  [`rtdists::dlba_norm()`](https://rdrr.io/pkg/rtdists/man/single-LBA.html)).

- silent:

  logical. Should the number of accumulators used be suppressed? Default
  is `FALSE` which prints the number of accumulators.

- n:

  desired number of trials (scalar integer).

- k:

  number of selections in each trial (scalar integer).

## Value

`dMRLBA` returns the density of each trial (a vector with one element
per row of `rt`). `rMRLBA` returns a `data.frame` with one row per trial
and columns `rt_1`, ..., `rt_k` and `response_1`, ..., `response_k`. A
selection that never happens (an accumulator whose drift rate is not
positive never finishes) is `NA`.

## Details

The MR-LBA is a race between independent linear ballistic accumulators,
one per response alternative. The first accumulator to reach its
threshold is the first selection, and the others keep racing, unchanged,
for the later selections. The density of a trial is therefore the
product of the finishing-time densities of the selected accumulators at
their RTs and of the probabilities that the other accumulators have not
finished by the last RT. With one selection per trial the functions give
the same values as
[`rtdists::dLBA()`](https://rdrr.io/pkg/rtdists/man/LBA.html) and
[`rtdists::rLBA()`](https://rdrr.io/pkg/rtdists/man/LBA.html).

In the notation of the section "The likelihood" of
[MRRDM](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md),
where it is derived (Equation 8), the density of the selections
\\\mathbf{c} = (c_1, \ldots, c_k)\\ at the decision times \\T_r = RT_r -
t_0\\ is \$\$p(\mathbf{c}, \mathbf{T}) = \prod\_{r=1}^{k} f\_{c_r}(T_r)
\prod\_{j \notin \mathcal{S}\_k} S_j(T_k), \quad 0 \< T_1 \< \cdots \<
T_k,\$\$ where \\f_j\\ and \\S_j = 1 - F_j\\ are the density and the
survival function of the finishing time of LBA accumulator \\j\\ (Brown
& Heathcote, 2008; see
[`rtdists::dlba_norm()`](https://rdrr.io/pkg/rtdists/man/single-LBA.html)),
and \\\mathcal{S}\_k\\ is the set of selected accumulators.

With `reset`, a selection sets the evidence of every accumulator that is
still racing to the given value, and each selection is a new race that
starts when the one before ends: the accumulators rise from `reset` at a
newly drawn drift rate. With \\\Delta_r = T_r - T\_{r-1}\\ the duration
of selection \\r\\ (\\T_0 = 0\\) and \\R_r\\ the set of accumulators
still racing after it, the density is then \$\$p(\mathbf{c}, \mathbf{T})
= \prod\_{r=1}^{k} \left\[ f\_{c_r}^{(r)}(\Delta_r) \prod\_{j \in R_r}
S_j^{(r)}(\Delta_r) \right\],\$\$ where \\f_j^{(1)}\\ and \\S_j^{(1)}\\
are the functions above, and for \\r \ge 2\\ they are those of an LBA
accumulator that starts at `reset` (no start point variability) with the
threshold `b`.

A trial can have fewer selections than `rt` has columns (`NA`), and a
`deadline` at which it was stopped, as described for
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md).

The following arguments are allowed as `...` drift rate parameters:

- `mean_v`, `sd_v`: mean and standard deviation of the normal
  distribution of the drift rate (`norm`).

- `shape_v`, and `rate_v` or `scale_v`: shape and rate (or scale) of the
  gamma distribution (`gamma`).

- `shape_v`, `scale_v`: shape and scale of the Frechet distribution
  (`frechet`).

- `meanlog_v`, `sdlog_v`: mean and standard deviation of the lognormal
  distribution on the log scale (`lnorm`).

The other parameters are given as in rtdists: `A` and `b` are a numeric
vector (recycled to the number of trials) for values that all
accumulators share, or a `list` of such vectors with one element per
accumulator. Unlike in rtdists, `t0` cannot differ between the
accumulators.

## References

Brown, S. D., & Heathcote, A. (2008). The simplest complete model of
choice response time: Linear ballistic accumulation. *Cognitive
Psychology*, 57(3), 153-178.
[doi:10.1016/j.cogpsych.2007.12.002](https://doi.org/10.1016/j.cogpsych.2007.12.002)

## See also

[`rtdists::dLBA()`](https://rdrr.io/pkg/rtdists/man/LBA.html) for the
LBA with one response per trial,
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
for the multi-response racing diffusion model, and
[`dMRrace()`](https://kiante-fernandez.github.io/mrssm/reference/dMRrace.md)
for a race between accumulators of your own.

## Examples

``` r
## generate random MR-LBA data: 3 of 4 accumulators are selected per trial
rt1 <- rMRLBA(500, k = 3, A = 0.5, b = 1, t0 = 0.5,
              mean_v = c(2.4, 1.6, 1.2, 0.8), sd_v = 1)
#> Results based on 4 accumulators/drift rates.
head(rt1)
#>        rt_1      rt_2      rt_3 response_1 response_2 response_3
#> 1 0.7071940 0.7144623 0.9289647          2          1          3
#> 2 0.8081580 0.9749775 0.9768280          2          3          1
#> 3 0.7713900 0.8674404 0.9572116          4          1          2
#> 4 0.7620074 1.1437716 2.0416343          1          3          4
#> 5 0.6309085 0.8216512 1.4048598          1          2          3
#> 6 0.7886494 0.8088291 0.9186817          4          1          3
prop.table(table(rt1$response_1))
#> 
#>     1     2     3     4 
#> 0.502 0.256 0.156 0.086 

# original parameters have 'high' log-likelihood:
sum(log(dMRLBA(rt1, A = 0.5, b = 1, t0 = 0.5,
               mean_v = c(2.4, 1.6, 1.2, 0.8), sd_v = 1)))
#> Results based on 4 accumulators/drift rates.
#> [1] -346.1749

# other distributions of the drift rate:
rt2 <- rMRLBA(500, k = 2, A = 0.5, b = 1, t0 = 0.5, shape_v = c(2, 1, 1),
              rate_v = 1, distribution = "gamma")
#> Results based on 3 accumulators/drift rates.
sum(log(dMRLBA(rt2, A = 0.5, b = 1, t0 = 0.5, shape_v = c(2, 1, 1),
               rate_v = 1, distribution = "gamma", silent = TRUE)))
#> [1] -940.2276
```
