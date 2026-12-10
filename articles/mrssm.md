# Building and fitting multi-response models

In a multi-response task a person makes several selections in a trial,
in some order, and each selection has a response time. `mrssm` gives the
likelihood of such data under race models and simulates from them. It
does not fit models: its density functions are handed to an optimizer or
a sampler.

This vignette builds and fits two models from start to finish:

1.  a value-based choice, in which two of four items are chosen and the
    items compete;
2.  a simple model of free recall, in which every recall starts a new
    race.

Both are fitted to data simulated from the model, so the estimates can
be compared with the values that generated the data.

``` r

library(mrssm)
set.seed(1)
```

## The data

The data have one row per trial. `rt_1`, `rt_2`, … are the response
times of the selections in the order they were made, in seconds from the
start of the trial. `response_1`, `response_2`, … say which alternative
each selection was, numbered from 1. The `r` functions return data in
this form and the `d` functions take them.

## Choosing two of four items

### The model

Each item has an accumulator: a diffusion that rises, with noise, to a
threshold `b`. The first accumulator to reach the threshold is the first
selection and the next one is the second. The accumulators that are left
keep the evidence they have.

The drift rate of an item is its value times a scaler. With `gamma`
above 0 the items compete: the drift rate of an item is lowered by
`gamma` times the highest drift rate among the other items that are
still racing. With `gamma = 1` an item is driven only by how much better
it is than its best competitor.

### Simulating

Every trial shows four items with different values, so the drift rates
are given per trial: a list with one vector per item.

``` r

values <- matrix(runif(300 * 4), 300, 4)
drift <- function(scaler) lapply(1:4, function(i) scaler * values[, i])

choices <- rMRRDM(300, k = 2, A = 0, b = 1.5, t0 = 0.3, v = drift(3),
                  gamma = 0.5, silent = TRUE)
head(choices, 3)
#>        rt_1      rt_2 response_1 response_2
#> 1 0.7154426 0.7601542          3          4
#> 2 0.5870478 0.7387440          3          4
#> 3 0.7876897 0.9937870          3          2
```

### Fitting

The negative log-likelihood is the sum of `-log(dMRRDM(...))` over the
trials. Here it is minimized with
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html). The non-decision time
`t0` is kept below the fastest first response time, because data before
`t0` are impossible.

``` r

nll <- function(p) {
  -sum(log(dMRRDM(choices, A = 0, b = p[["b"]], t0 = p[["t0"]],
                  v = drift(p[["scaler"]]), gamma = p[["gamma"]],
                  silent = TRUE)))
}
lower <- c(scaler = 0.1, gamma = 0, b = 0.1, t0 = 0)
upper <- c(scaler = 10, gamma = 1, b = 5, t0 = min(choices$rt_1) - 0.01)
fit <- nlminb(c(scaler = 2, gamma = 0.2, b = 1, t0 = 0.1), nll,
              lower = lower, upper = upper)
round(rbind(true = c(3, 0.5, 1.5, 0.3), estimate = fit$par), 2)
#>          scaler gamma    b   t0
#> true       3.00  0.50 1.50 0.30
#> estimate   3.09  0.54 1.39 0.31
```

### Checking the fit

A fitted model should reproduce the data. Simulate the same trials from
the estimates and compare a few summaries: how often the item with the
highest value is selected first, and the median response time of each
selection.

``` r

est <- fit$par
predicted <- rMRRDM(300, k = 2, A = 0, b = est[["b"]], t0 = est[["t0"]],
                    v = drift(est[["scaler"]]), gamma = est[["gamma"]],
                    silent = TRUE)
best <- max.col(values)
summaries <- function(d) {
  c(best_first = mean(d$response_1 == best), median_rt_1 = median(d$rt_1),
    median_rt_2 = median(d$rt_2))
}
round(rbind(observed = summaries(choices), predicted = summaries(predicted)),
      2)
#>           best_first median_rt_1 median_rt_2
#> observed        0.63        0.88        1.53
#> predicted       0.62        0.88        1.54
```

### Is there competition?

The model without competition is the same model with `gamma = 0`. Twice
the difference of the two log-likelihoods can be compared with a
chi-square distribution with one degree of freedom.

``` r

free <- c("scaler", "b", "t0")
fit0 <- nlminb(c(scaler = 2, b = 1, t0 = 0.1),
               function(p) nll(c(p, gamma = 0)),
               lower = lower[free], upper = upper[free])
statistic <- 2 * (fit0$objective - fit$objective)
c(statistic = statistic, p = pchisq(statistic, 1, lower.tail = FALSE))
#>    statistic            p 
#> 1.417195e+02 1.120015e-32
```

### Gradients

[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) above approximates the
gradient by finite differences. With the package RTMB the gradient is
exact:
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
can be differentiated automatically. The function is written with the
parameters by position and recorded once; its gradient is then cheap and
does not get slower with more parameters. The same function can be given
to `StanEstimators::stan_sample()` with `grad_fun = "RTMB"` to sample
from a posterior.

``` r

nll_ad <- function(p) {
  -sum(log(dMRRDM(choices, A = 0, b = p[3], t0 = p[4], v = drift(p[1]),
                  gamma = p[2], silent = TRUE)))
}
start <- c(2, 0.2, 1, 0.1)
obj <- RTMB::MakeADFun(function(par) nll_ad(par$p), list(p = start),
                       silent = TRUE)
# the gradient at the starting values
round(as.vector(obj$gr(start)), 1)
#> [1]   279.3 -1192.3 -1224.9 -1243.8

fit_ad <- nlminb(start, obj$fn, obj$gr, lower = lower, upper = upper)
round(rbind(`finite differences` = fit$par, `exact gradient` = fit_ad$par), 2)
#>                    scaler gamma    b   t0
#> finite differences   3.09  0.54 1.39 0.31
#> exact gradient       3.09  0.54 1.39 0.31
```

## Free recall

### The model

A person studies a list of five words and then recalls them in any
order. Each word has an accumulator, and a recall is the selection of a
word. Two things differ from the choice model:

- After a recall, the accumulators of the other words start again from 0
  (`reset = 0`). Each recall is then a new race among the words not
  recalled yet, timed from the recall before.
- The drift rates depend on what was just recalled: the word that
  followed it in the list gets a boost, because people tend to recall
  neighbors in the order they studied them.

The second point is a rule of our own, so it goes in as a `drift_fun`: a
function that gets the drift rates in `v`, the number `i` of the
selection, which accumulators are still `racing`, and the earlier
selections (`response`) with their response times (`rt`), and returns
the drift rates for that selection. The same function is used to
simulate and to compute the likelihood.

``` r

cue <- function(boost) {
  function(v, i, racing, response, rt) {
    if (i == 1) v else v + boost * (col(v) == response[, i - 1] + 1)
  }
}
```

### Simulating

Recall stops after 10 seconds, so some lists have fewer than five
recalls. The recalls that would have come later are set to `NA`.

``` r

lists <- rMRRDM(200, k = 5, A = 0, b = 1.5, t0 = 0.5, v = rep(0.4, 5),
                drift_fun = cue(1), reset = 0, silent = TRUE)
rt <- as.matrix(lists[1:5])
response <- as.matrix(lists[6:10])
late <- rt > 10
rt[late] <- NA
response[late] <- NA
table(recalls = rowSums(!is.na(rt)))
#> recalls
#>   3   4   5 
#>   2  34 164
```

### Fitting

`deadline = 10` tells the density that a list with fewer than five
recalls was stopped at 10 seconds: its likelihood then includes that no
other word was recalled in the time that was left.

``` r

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
#> estimate 1.46 0.52 0.37  0.97
```

### Checking the fit

The boost should show in the data as recalls that follow the word
recalled before. Compare how often that happens, and how many words are
recalled, in the data and in lists simulated from the estimates.

``` r

est <- fit$par
simulated <- rMRRDM(200, k = 5, A = 0, b = est[["b"]], t0 = est[["t0"]],
                    v = rep(est[["v"]], 5), drift_fun = cue(est[["boost"]]),
                    reset = 0, silent = TRUE)
rt_sim <- as.matrix(simulated[1:5])
response_sim <- as.matrix(simulated[6:10])
response_sim[rt_sim > 10] <- NA
summaries <- function(response) {
  c(next_word = mean(response[, -1] == response[, -5] + 1, na.rm = TRUE),
    recalled = mean(rowSums(!is.na(response))))
}
round(rbind(observed = summaries(response), predicted = summaries(response_sim)),
      2)
#>           next_word recalled
#> observed       0.36     4.81
#> predicted      0.35     4.84
```

## Going further

- [`?MRRDM`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
  describes every argument and gives the likelihood, with the conditions
  under which the gradient can be computed automatically.
- `st0` lets the non-decision time vary from trial to trial.
- [`?MRLBA`](https://kiante-fernandez.github.io/mrssm/reference/MRLBA.md)
  has the same models with linear ballistic accumulators.
- [`?dMRrace`](https://kiante-fernandez.github.io/mrssm/reference/dMRrace.md)
  takes an accumulator of your own, given the density and the
  distribution function of its finishing time. A recall model in which
  the drift rates also vary from recall to recall is built that way in
  its examples.
