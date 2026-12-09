
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mrssm: Multi-Response Sequential Sampling Models in R

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

`mrssm` provides density and random generation functions for
multi-response sequential sampling models. In a multi-response task a
person selects several of the alternatives, and each selection has a
response time. The models are races between accumulators, one per
alternative.

## Installation

``` r
devtools::install_github("kiante-fernandez/mrssm")
```

## Usage

The `r` functions simulate trials and the `d` functions give their
density. The arguments are those of the `rtdists` functions for the same
model (`dRDM()`, `dLBA()`), plus the number of selections `k`. With one
selection per trial the functions give the same values as `rtdists`.

``` r
library(mrssm)
set.seed(1)

# 3 of 4 accumulators are selected in each trial
v <- c(2.4, 1.6, 1.2, 0.8)
rt1 <- rMRRDM(500, k = 3, A = 0.5, b = 1, t0 = 0.5, v = v)
#> Results based on 4 accumulators/drift rates.
head(rt1, 3)
#>        rt_1      rt_2      rt_3 response_1 response_2 response_3
#> 1 0.6986267 0.7459425 1.2786454          4          3          1
#> 2 0.5839219 0.6708623 0.7662367          3          2          4
#> 3 0.6503194 0.6546429 1.1490218          3          1          4

# log-likelihood of the data at the generating parameters
sum(log(dMRRDM(rt1, A = 0.5, b = 1, t0 = 0.5, v = v)))
#> Results based on 4 accumulators/drift rates.
#> [1] -270.1257
```

## Models of your own

The package has two models, the MR-RDM and the MR-LBA, and the means to
build others on them:

- `drift_fun`, a function of your own that gives the drift rates of each
  selection from the selections made before it. `dMRRDM()` and
  `rMRRDM()` both take it, so one rule gives a model its density and its
  simulator.
- `dMRrace()`, the density of the race for an accumulator of your own,
  given the density and the distribution function of its finishing time.
- Trials with fewer selections than the others (`NA`), and a `deadline`
  at which a trial was stopped.

``` r
# the drift rates are divided by those of the accumulators still racing
normalize <- function(v, i, racing, response, rt) {
  3 * v / (0.5 + rowSums(v * racing))
}
rt2 <- rMRRDM(500, k = 2, A = 0, b = 1, t0 = 0.3, v = v, drift_fun = normalize)
#> Results based on 4 accumulators/drift rates.
sum(log(dMRRDM(rt2, A = 0, b = 1, t0 = 0.3, v = v, drift_fun = normalize)))
#> Results based on 4 accumulators/drift rates.
#> [1] -1007.214
```

## Reference

Fernandez, K. A., Callaway, F., Karmarkar, U. R., & Krajbich, I. A
multi-response sequential sampling model of the order and timing of
selections. Manuscript.

## License

MIT License.
