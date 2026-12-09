skip_if_not_installed("RTMB")

# f(p) on an RTMB tape, and its gradient there and by central differences.
tape <- function(f, p) {
  RTMB::MakeADFun(function(par) f(par$p), list(p = p), silent = TRUE)
}
differences <- function(f, p, h = 1e-6) {
  vapply(seq_along(p), function(i) {
    step <- replace(numeric(length(p)), i, h)
    (f(p + step) - f(p - step)) / (2 * h)
  }, 0)
}
expect_taped <- function(f, p) {
  obj <- tape(f, p)
  expect_equal(obj$fn(p), f(p), tolerance = 1e-12)
  expect_equal(as.vector(obj$gr(p)), differences(f, p), tolerance = 1e-5)
}

ll <- function(...) sum(log(dMRRDM(..., silent = TRUE)))
v <- lapply(1:4, function(i) outer(values[, i], c(1.7, 1.2, 2.3)))
# drift rate = value x a scaler for each selection
scaled <- function(s) lapply(1:4, function(i) outer(values[, i], s))
p6 <- c(1.7, 1.2, 2.3, 0.4, 1.4, 0.25)

test_that("RTMB differentiates dMRRDM when the drift rates change", {
  expect_taped(function(p) {
    ll(rt, response, A = 0, b = p[5], t0 = p[6], v = scaled(p[1:3]),
       gamma = p[4])
  }, p6)
  # one parameter only: the others are plain numbers
  expect_taped(function(p) {
    ll(rt, response, A = 0, b = p, t0 = 0.25, v = v, gamma = 0.4)
  }, 1.4)
  expect_taped(function(p) {
    ll(rt, response, A = 0, b = 1.4, t0 = 0.25, v = scaled(c(p, 1.2, 2.3)),
       gamma = 0.4)
  }, 1.7)
  expect_taped(function(p) {
    ll(rt, response, A = 0, b = 1.4, t0 = 0.25, v = v, gamma = p)
  }, 0.4)
  expect_taped(function(p) {
    ll(rt, response, A = 0, b = 1.4, t0 = p, v = v, gamma = 0.4)
  }, 0.25)
  # a start interval
  expect_taped(function(p) {
    ll(rt, response, A = p[4], b = p[2], t0 = p[3], v = scaled(rep(p[1], 3)),
       gamma = 0.4)
  }, c(1.7, 1.4, 0.25, 0.5))
  # a drift_fun: logistic competition between the values
  best <- array(0, c(4, 4, 3))
  racing <- matrix(TRUE, 4, 4)
  for (i in 1:3) {
    other <- replace(values, !racing, -Inf)
    best[, , i] <- vapply(1:4, function(j) apply(other[, -j], 1, max),
                          numeric(4))
    racing[cbind(1:4, response[, i])] <- FALSE
  }
  expect_taped(function(p) {
    rule <- function(v, i, racing, response, rt) {
      p[i] / (1 + exp(-p[4] * (v - best[, , i])))
    }
    ll(rt, response, A = 0, b = p[5], t0 = p[6],
       v = lapply(1:4, function(i) values[, i]), drift_fun = rule)
  }, c(1.7, 1.2, 2.3, 5, 1.4, 0.25))
})

test_that("RTMB differentiates the closed forms, resets and deadlines", {
  # drift rates that do not change: the value is that of the rtdists path
  expect_taped(function(p) {
    ll(rt, response, A = p[4], b = p[2], t0 = p[3], v = p[1] * values[1, ])
  }, c(1.7, 1.4, 0.25, 0.5))
  expect_taped(function(p) {
    ll(rt, response, A = 0, b = p[2], t0 = p[3], v = scaled(rep(p[1], 3)),
       gamma = 0.4, reset = p[4])
  }, c(1.7, 1.4, 0.25, 0.2))
  # trials that stopped early
  stopped <- rt
  stopped[1, 3] <- NA
  stopped[2, 2:3] <- NA
  picked <- replace(response, is.na(stopped), NA)
  expect_taped(function(p) {
    ll(stopped, picked, A = 0, b = p[5], t0 = p[6], v = scaled(p[1:3]),
       gamma = p[4], deadline = 4)
  }, p6)
})

test_that("RTMB differentiates dMRrace with an accumulator of its own", {
  # a diffusion whose drift rate varies between races (sd eta)
  d_acc <- function(rt, A, b, t0, v, eta) {
    t <- rt - t0
    k <- 1 + eta^2 * t
    b / sqrt(2 * pi * t^3 * k) * exp(-(b - v * t)^2 / (2 * t * k))
  }
  p_acc <- function(rt, A, b, t0, v, eta) {
    t <- rt - t0
    sk <- sqrt(t * (1 + eta^2 * t))
    RTMB::pnorm((v * t - b) / sk) + exp(2 * b * v + 2 * (b * eta)^2) *
      RTMB::pnorm(-((v + 2 * b * eta^2) * t + b) / sk)
  }
  race <- function(p, ...) {
    dMRrace(rt, response, d_acc, p_acc, A = 0, b = p[2], t0 = p[3],
            v = scaled(rep(p[1], 3)), eta = p[4], reset = 0, silent = TRUE,
            ...)
  }
  p <- c(1.7, 1.4, 0.25, 0.5)
  expect_taped(function(p) sum(log(race(p))), p)
  expect_taped(function(p) sum(log(race(p, each = TRUE))), p)
})

test_that("a tape stays accurate away from where it was recorded", {
  f <- function(p) {
    ll(rt, response, A = 0, b = p[5], t0 = p[6], v = scaled(p[1:3]),
       gamma = p[4])
  }
  obj <- tape(f, p6)
  # its grids keep the number of nodes they had at p6
  for (moved in list(p6 * 1.5, p6 * 0.6, p6 * c(2, 0.5, 1, 2, 0.7, 1.3))) {
    expect_equal(obj$fn(moved), f(moved), tolerance = 1e-8)
  }
})

test_that("what cannot be differentiated is reported", {
  expect_error(tape(function(p) {
    ll(rt, response, A = 0, b = p[1], t0 = 0.25, v = v_trial, gamma = 0.4,
       st0 = 0.1)
  }, 1.4), "st0 is not available under automatic differentiation")
  expect_error(tape(function(p) {
    ll(rt, response, A = 0, b = 1.4, t0 = 0.25, v = v_trial, st0 = p[1])
  }, 0.1), "st0 cannot be a parameter")
  expect_error(tape(function(p) {
    sum(log(dMRLBA(rt, response, A = 0.5, b = p[1], t0 = 0.25,
                   mean_v = c(1, 1, 1, 1), sd_v = 1, silent = TRUE)))
  }, 1.4), "dMRLBA cannot be differentiated")
})
