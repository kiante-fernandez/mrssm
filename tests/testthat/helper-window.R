# Probability that accumulator 1 is selected first, by RT `by`, and accumulator
# 2 second, within `within` seconds: in simulated trials (hit) and from a
# density(rt, response) integrated over the two RTs (window).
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
