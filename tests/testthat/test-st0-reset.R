v3 <- c(1.2, 0.8, 0.5)
# three trials of two selections
rt <- rbind(c(.62, .95), c(.71, .88), c(.55, 1.20))
response <- rbind(c(1, 2), c(2, 3), c(3, 1))
changing <- list(matrix(c(1.6, 1.0), 1), matrix(c(1.1, 1.4), 1),
                 matrix(c(0.7, 0.9), 1))
# probability that accumulator 1 is selected first, by RT 0.9, and
# accumulator 2 second, within 0.6 s: in simulated trials, and from a density
hit <- function(sim) {
  mean(!is.na(sim$rt_2) & sim$response_1 == 1 & sim$response_2 == 2 &
         sim$rt_1 <= 0.9 & sim$rt_2 - sim$rt_1 <= 0.6)
}
window <- function(density) {
  inner <- function(rt_1) {
    vapply(rt_1, function(x) {
      f <- function(y) density(cbind(x, y), cbind(rep(1, length(y)), 2))
      integrate(f, x, x + 0.6, rel.tol = 1e-5)$value
    }, 0)
  }
  integrate(inner, 0.2, 0.9, rel.tol = 1e-5)$value
}
expect_close <- function(simulated, p, n) {
  expect_lt(abs(simulated - p), 4 * sqrt(p * (1 - p) / n))
}

test_that("with one selection st0 is that of rtdists", {
  set.seed(1)
  rt1 <- runif(8, 0.5, 2)
  r1 <- sample(3, 8, TRUE)
  expect_equal(
    dMRRDM(rt1, r1, A = 0.4, b = 1.1, t0 = 0.2, v = v3, st0 = 0.3,
           silent = TRUE),
    rtdists::dRDM(rt1, r1, A = 0.4, b = 1.1, t0 = 0.2, v = v3, st0 = 0.3,
                  silent = TRUE)
  )
  lba <- function(f, rt, response, st0) {
    f(rt, response, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3, sd_v = 0.4,
      st0 = st0, silent = TRUE)
  }
  expect_equal(lba(dMRLBA, rt1, r1, 0.3), lba(rtdists::dLBA, rt1, r1, 0.3))
  # a trialwise st0 belongs to its trial. (rtdists::dLBA 0.12-0 is not the
  # reference here: within each response it takes the first elements of st0.)
  st0 <- rep(c(0.3, 0), 4)
  expect_equal(
    lba(dMRLBA, rt1, r1, st0),
    vapply(1:8, function(i) lba(rtdists::dLBA, rt1[i], r1[i], st0[i]), 0)
  )
})

test_that("st0 averages the density over earlier RTs", {
  u <- (seq_len(2000) - 0.5) / 2000 * 0.3
  average <- function(density) {
    vapply(1:3, function(i) {
      mean(density(cbind(rt[i, 1] - u, rt[i, 2] - u),
                   response[rep(i, length(u)), ]))
    }, 0)
  }
  stationary <- function(rt, response, ...) {
    dMRRDM(rt, response, A = 0.4, b = 1.1, t0 = 0.2, v = v3, silent = TRUE,
           ...)
  }
  expect_equal(stationary(rt, response, st0 = 0.3), average(stationary),
               tolerance = 1e-6)
  competing <- function(rt, response, ...) {
    dMRRDM(rt, response, A = 0, b = 1.1, t0 = 0.2, v = changing, gamma = 0.5,
           silent = TRUE, ...)
  }
  expect_equal(competing(rt, response, st0 = 0.3), average(competing),
               tolerance = 1e-6)
})

test_that("the simulators add st0 once per trial", {
  set.seed(1)
  n <- 2e5
  sim <- rMRRDM(n, k = 2, A = 0.4, b = 1.1, t0 = 0.2, v = v3, st0 = 0.3,
                silent = TRUE)
  p <- rtdists::pRDM(0.9, 1, A = 0.4, b = 1.1, t0 = 0.2, v = v3, st0 = 0.3,
                     silent = TRUE)
  expect_close(mean(sim$rt_1 <= 0.9 & sim$response_1 == 1), p, n)
  # the time between the selections is as without st0
  plain <- rMRRDM(n, k = 2, A = 0.4, b = 1.1, t0 = 0.2, v = v3,
                  silent = TRUE)
  p <- mean(plain$rt_2 - plain$rt_1 <= 0.3)
  expect_lt(abs(mean(sim$rt_2 - sim$rt_1 <= 0.3) - p),
            4 * sqrt(2 * p * (1 - p) / n))
})

test_that("a reset makes each selection a new race from the reset value", {
  # by hand, with the single-accumulator functions of rtdists: after the
  # first selection accumulators 2 and 3 start at 0.3, that is 0.8 from b
  d <- function(t, b, v, t0 = 0, A = 0) rtdists::dwald(t, A, b, t0, v)
  s <- function(t, b, v, t0 = 0, A = 0) 1 - rtdists::pwald(t, A, b, t0, v)
  by_hand <- d(.62, 1.1, 1.2, .2, .4) * s(.62, 1.1, .8, .2, .4) *
    s(.62, 1.1, .5, .2, .4) * d(.33, 0.8, .8) * s(.33, 0.8, .5)
  expect_equal(dMRRDM(rt, response, A = 0.4, b = 1.1, t0 = 0.2, v = v3,
                      reset = 0.3, silent = TRUE)[1], by_hand)
  # the same through the diffusion functions (v as matrices)
  same <- lapply(v3, function(x) matrix(x, 1, 2))
  expect_equal(
    dMRRDM(rt, response, A = 0, b = 1.1, t0 = 0.2, v = same, reset = 0.3,
           silent = TRUE),
    dMRRDM(rt, response, A = 0, b = 1.1, t0 = 0.2, v = v3, reset = 0.3,
           silent = TRUE)
  )
  # with one selection nothing is reset
  expect_equal(
    dMRRDM(rt[, 1], response[, 1], A = 0.4, b = 1.1, t0 = 0.2, v = v3,
           reset = 0.3, silent = TRUE),
    dMRRDM(rt[, 1], response[, 1], A = 0.4, b = 1.1, t0 = 0.2, v = v3,
           silent = TRUE)
  )
})

test_that("the simulators draw from the density of a race that resets", {
  set.seed(1)
  n <- 2e5
  sim <- rMRRDM(n, k = 2, A = 0, b = 1.1, t0 = 0.2, v = changing,
                gamma = 0.5, reset = 0.3, silent = TRUE)
  p <- window(function(rt, response) {
    dMRRDM(rt, response, A = 0, b = 1.1, t0 = 0.2, v = changing, gamma = 0.5,
           reset = 0.3, silent = TRUE)
  })
  expect_close(hit(sim), p, n)

  sim <- rMRLBA(n, k = 2, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3,
                sd_v = 0.4, reset = 0.3, silent = TRUE)
  p <- window(function(rt, response) {
    dMRLBA(rt, response, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3, sd_v = 0.4,
           reset = 0.3, silent = TRUE)
  })
  expect_close(hit(sim), p, n)
})

test_that("st0 and reset are checked", {
  d <- function(...) {
    dMRRDM(rt, response, A = 0, b = 1.1, v = v3, silent = TRUE, ...)
  }
  expect_error(d(t0 = 0.2, reset = 1.2), "reset needs to be smaller than b")
  expect_error(d(t0 = list(0.2, 0.2, 0.3), reset = 0.3),
               "t0 needs to be one value")
  expect_error(d(t0 = 0.2, st0 = -1), "st0 needs to be")
})
