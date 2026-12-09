# Four trials of choosing 3 of 4 items with these values.
values <- rbind(c(.9, .6, .4, .2), c(.3, .8, .5, .7),
                c(.55, .45, .95, .15), c(.25, .35, .65, .85))
response <- rbind(c(1, 2, 3), c(2, 4, 1), c(3, 1, 4), c(4, 3, 2))
rt <- rbind(c(.62, .95, 1.40), c(.71, .88, 1.93),
            c(.55, 1.20, 2.60), c(.80, .81, 1.10))
# The drift rate of an item is 1.7 times its value.
v_trial <- lapply(1:4, function(i) 1.7 * values[, i])

# Three accumulators: drift rates, and drift rates for each of two selections.
v3 <- c(1.2, 0.8, 0.5)
v_changing <- list(matrix(c(1.6, 1.0), 1), matrix(c(1.1, 1.4), 1),
                 matrix(c(0.7, 0.9), 1))

# P(accumulator 1 first by `by`, then accumulator 2 within `within`): in
# simulated trials (hit), and from a density integrated over both RTs (window).
hit <- function(sim, by = 0.9, within = 0.6) {
  mean(!is.na(sim$rt_2) & sim$response_1 == 1 & sim$response_2 == 2 &
         sim$rt_1 <= by & sim$rt_2 - sim$rt_1 <= within)
}

window <- function(density, by = 0.9, within = 0.6, rel.tol = 1e-5) {
  inner <- function(rt_1) {
    vapply(rt_1, function(x) {
      f <- function(y) density(cbind(x, y), cbind(rep(1, length(y)), 2))
      integrate(f, x, x + within, rel.tol = rel.tol)$value
    }, 0)
  }
  integrate(inner, 0.2, by, rel.tol = rel.tol)$value
}

# A proportion in n simulated trials is within 4 standard errors of p.
expect_close <- function(simulated, p, n) {
  expect_lt(abs(simulated - p), 4 * sqrt(p * (1 - p) / n))
}

# The best value among the other accumulators that are still racing.
best_other <- function(v, racing) {
  v[!racing] <- -Inf
  vapply(seq_len(ncol(v)), function(j) {
    do.call(pmax, asplit(v[, -j, drop = FALSE], 2))
  }, numeric(nrow(v)))
}
