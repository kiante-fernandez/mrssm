
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mrssm: Multi-Response Sequential Sampling Models in R <img src="man/figures/logo.png" align="right" height="139" alt="mrssm logo: accumulators reaching a threshold in order" />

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

The package has compiled code, so installing it from GitHub needs a C++
compiler (Rtools on Windows, the Xcode command line tools on macOS).

## Usage

The `r` functions simulate trials and the `d` functions give their
density. The arguments are those of the `rtdists` functions for the same
model (`dRDM()`, `dLBA()`), plus the number of selections `k`. With one
selection per trial and drift rates of 0 or above, the functions give
the same values as `rtdists`.

``` r
library(mrssm)
set.seed(1)

# 3 of 4 accumulators are selected in each trial
v <- c(2.4, 1.6, 1.2, 0.8)
rt1 <- rMRRDM(500, k = 3, A = 0.5, b = 1, t0 = 0.5, v = v)
head(rt1, 3)
#>        rt_1      rt_2      rt_3 response_1 response_2 response_3
#> 1 0.6986267 0.7459425 1.2786454          4          3          1
#> 2 0.5839219 0.6708623 0.7662367          3          2          4
#> 3 0.6503194 0.6546429 1.1490218          3          1          4

# log-likelihood of the data at the generating parameters
sum(log(dMRRDM(rt1, A = 0.5, b = 1, t0 = 0.5, v = v)))
#> [1] -270.1257
```

The response times of the first, second and third selection:

``` r
colors <- c("#E64B35", "#00A087", "#3C5488")
curves <- lapply(rt1[1:3], density, from = 0.5, to = 2.5)
par(mar = c(4, 4, 1, 1), las = 1, bty = "n")
top <- max(sapply(curves, function(d) max(d$y)))
plot(NULL, xlim = c(0.5, 2.5), ylim = c(0, top), xlab = "Response time (s)",
     ylab = "Density")
for (i in 1:3) {
  x <- curves[[i]]$x
  polygon(c(x[1], x, x[length(x)]), c(0, curves[[i]]$y, 0),
          col = adjustcolor(colors[i], 0.3), border = colors[i], lwd = 2)
}
legend("topright", paste("selection", 1:3), fill = adjustcolor(colors, 0.6),
       border = colors, bty = "n")
```

<img src="man/figures/README-rt-by-selection-1.png" alt="Distributions of the response times of the first, second and third selection: each later selection is slower and more spread out."  />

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
sum(log(dMRRDM(rt2, A = 0, b = 1, t0 = 0.3, v = v, drift_fun = normalize)))
#> [1] -1052.575
```

## Fitting

The package does not fit models. A `d` function gives the likelihood of
the data, which any optimizer or sampler that takes an R function can
use. Two examples with `nlminb()`, each fitted to data simulated from
the model.

Choosing 2 of 4 items: the drift rate of an item is its value times a
scaler, and the items that are still racing compete (`gamma`).

``` r
values <- matrix(runif(300 * 4), 300, 4)
drift <- function(scale) lapply(1:4, function(i) scale * values[, i])
choices <- rMRRDM(300, k = 2, A = 0, b = 1.5, t0 = 0.3, v = drift(3),
                  gamma = 0.5, silent = TRUE)

nll <- function(p) {
  -sum(log(dMRRDM(choices, A = 0, b = p[["b"]], t0 = p[["t0"]],
                  v = drift(p[["scale"]]), gamma = p[["gamma"]],
                  silent = TRUE)))
}
fit <- nlminb(c(scale = 2, gamma = 0.2, b = 1, t0 = 0.1), nll,
              lower = c(0.1, 0, 0.1, 0),
              upper = c(10, 1, 5, min(choices$rt_1) - 0.01))
round(rbind(true = c(3, 0.5, 1.5, 0.3), estimate = fit$par), 2)
#>          scale gamma    b   t0
#> true      3.00  0.50 1.50 0.30
#> estimate  2.96  0.43 1.63 0.28
```

A simple model of free recall of five words: each recall is a new race
among the words not recalled yet (`reset = 0`), the word after the one
just recalled gets a boost (a `drift_fun`), and recall stops after 10 s
(`deadline`).

``` r
cue <- function(boost) {
  function(v, i, racing, response, rt) {
    if (i == 1) v else v + boost * (col(v) == response[, i - 1] + 1)
  }
}
lists <- rMRRDM(200, k = 5, A = 0, b = 1.5, t0 = 0.5, v = rep(0.4, 5),
                drift_fun = cue(1), reset = 0, silent = TRUE)
rt <- as.matrix(lists[1:5])
response <- as.matrix(lists[6:10])
late <- rt > 10
rt[late] <- NA
response[late] <- NA

nll <- function(p) {
  -sum(log(dMRRDM(rt, response, A = 0, b = p[["b"]], t0 = p[["t0"]],
                  v = rep(p[["v"]], 5), drift_fun = cue(p[["boost"]]),
                  reset = 0, deadline = 10, silent = TRUE)))
}
fit <- nlminb(c(b = 1, t0 = 0.2, v = 1, boost = 0), nll,
              lower = c(0.1, 0, -5, -5),
              upper = c(5, min(rt[, 1], na.rm = TRUE) - 0.01, 5, 5))
round(rbind(true = c(1.5, 0.5, 0.4, 1), estimate = fit$par), 2)
#>             b   t0    v boost
#> true     1.50 0.50 0.40  1.00
#> estimate 1.52 0.49 0.41  1.04
```

For an accumulator that the package does not have (a drift rate that
varies between recalls, for example), see `?dMRrace`.

`vignette("mrssm")` goes through both examples in more detail: the
model, the fit, and a check of the fit.

## Reference

Fernandez, K. A., Callaway, F., Karmarkar, U. R., & Krajbich, I. A
multi-response sequential sampling model of the order and timing of
selections. Manuscript.

## License

GPL (\>= 3), the license of `rtdists`.
