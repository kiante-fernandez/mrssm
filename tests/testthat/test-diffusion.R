# Drift rate = value x a scaler that differs between the three selections.
v <- lapply(1:4, function(i) outer(values[, i], c(1.7, 1.2, 2.3)))
d <- function(gamma = 0, rt. = rt, v. = v, A = 0) {
  dMRRDM(rt., response, A = A, b = 1.4, t0 = 0.25, v = v., gamma = gamma,
         silent = TRUE)
}

test_that("dMRRDM equals the quadrature likelihood of the choose_k code", {
  # reference values from the choose_k analysis code, for gamma = 0, 0.4, 1
  stored <- list(
    c(-1.7519891494, -3.0524385911, -4.4115691119, -1.2634544637),
    c(-2.3865724578, -3.6517313089, -5.0110573371, -2.2890479605),
    c(-4.1117524241, -5.9613775949, -7.1331303761, -4.8311615492)
  )
  ours <- lapply(c(0, 0.4, 1), function(gamma) log(d(gamma)))
  for (i in 1:3) {
    expect_equal(ours[[i]][1:3], stored[[i]][1:3], tolerance = 1e-8)
    # two selections 10 ms apart: too close for the fixed grid of that code
    expect_equal(ours[[i]][4], stored[[i]][4], tolerance = 1e-4)
  }
})

test_that("drift rates that do not change give the closed-form density", {
  same <- lapply(1:4, function(i) outer(1.7 * values[, i], c(1, 1, 1)))
  # for a start at 0 and for a start interval
  for (A in c(0, 0.6)) {
    closed <- dMRRDM(rt, response, A = A, b = 1.4, t0 = 0.25, v = v_trial,
                     silent = TRUE)
    expect_equal(d(v. = same, A = A), closed, tolerance = 1e-10)
  }
  # one row for all trials, and one gamma per selection
  one_row <- lapply(c(2, 1.5, 1, 0.5), function(x) matrix(x * 1:3, 1))
  all_rows <- lapply(c(2, 1.5, 1, 0.5), function(x) outer(rep(x, 4), 1:3))
  expect_equal(d(c(0.3, 0.3, 0.3), v. = one_row), d(0.3, v. = all_rows))
})

test_that("the grid follows an accumulator that moves far from 0", {
  # an accumulator with a drift rate of -6 is never selected and all but
  # never finishes, so it leaves the density unchanged
  v <- list(matrix(c(1.0, 1.2), 1), matrix(c(0.8, 1.1), 1),
            matrix(c(0.5, 0.6), 1), matrix(c(-6, -6), 1))
  d <- function(v) {
    dMRRDM(cbind(3.2, 6.1), cbind(1, 2), A = 0, b = 1.5, t0 = 0.2, v = v,
           silent = TRUE)
  }
  expect_equal(d(v), d(v[1:3]), tolerance = 1e-7)
  # the kernel is the position density for each pair of values
  x <- c(-3, 0.2, 1.1)
  x0 <- c(-1, 0.5)
  expect_equal(
    position_kernel(x, 0.4, x0, 1.5, 0.8),
    outer(x, x0, function(x, x0) position_density(x, 0.4, x0, 1.5, 0.8))
  )
})

test_that("a start interval averages the functions of a start at a point", {
  average <- function(f, ...) {
    integrate(function(x0) f(x0 = x0, ...), 0, 0.6, rel.tol = 1e-10)$value /
      0.6
  }
  # a drift rate of either sign, and of 0
  for (v in c(1.3, 0, -0.8)) {
    expect_equal(wald_pdf_start(0.5, 0.6, 1.4, v),
                 average(wald_pdf_from, t = 0.5, b = 1.4, v = v))
    expect_equal(wald_surv_start(0.5, 0.6, 1.4, v),
                 average(wald_surv_from, t = 0.5, b = 1.4, v = v))
    expect_equal(position_start(0.9, 0.5, 0.6, 1.4, v),
                 average(position_density, x = 0.9, t = 0.5, b = 1.4, v = v))
  }
})

test_that("competition lowers a drift rate by the best racing competitor", {
  base <- rbind(c(2, 1, 0.5))
  expect_equal(compete(base, rbind(c(TRUE, TRUE, TRUE)), 0.5),
               rbind(c(1.5, 0, -0.5)))
  expect_equal(compete(base, rbind(c(FALSE, TRUE, TRUE)), 0.5)[, 2:3],
               c(0.75, 0))
  expect_equal(compete(base, rbind(c(FALSE, FALSE, TRUE)), 0.5)[, 3], 0.5)
  # with one selection, the RDM with those drift rates (all positive here)
  rt1 <- c(0.5, 0.9, 1.4)
  r1 <- c(1, 2, 1)
  expect_equal(
    dMRRDM(rt1, r1, A = 0, b = 1.2, t0 = 0.2, v = c(2, 1.6, 1.4),
           gamma = 0.5, silent = TRUE),
    rtdists::dRDM(rt1, r1, A = 0, b = 1.2, t0 = 0.2, v = c(1.2, 0.6, 0.4),
                  silent = TRUE)
  )
})

test_that("rMRRDM draws from the density when the drift rates change", {
  set.seed(1)
  n <- 2e5
  sim <- rMRRDM(n, k = 2, A = 0.4, b = 1.2, t0 = 0.2, v = v_changing,
                gamma = 0.5, silent = TRUE)
  p <- window(function(rt, response) {
    dMRRDM(rt, response, A = 0.4, b = 1.2, t0 = 0.2, v = v_changing,
           gamma = 0.5, silent = TRUE)
  }, rel.tol = 1e-4)
  expect_close(hit(sim), p, n)
})

test_that("a race that stops early leaves the later selections NA", {
  set.seed(1)
  sim <- rMRRDM(200, k = 3, A = 0, b = 1, t0 = 0.1, v = c(1, -2, -2),
                gamma = 0.5, silent = TRUE)
  expect_true(anyNA(sim$rt_3))
  expect_equal(is.na(sim$rt_3), is.na(sim$response_3))
  expect_true(all(is.na(sim$rt_3[is.na(sim$rt_2)])))
  expect_true(all(sim$rt_2 > sim$rt_1, na.rm = TRUE))
})

test_that("what the changing-drift density cannot do is reported", {
  expect_error(d(A = 2), "b cannot be smaller than A")
  expect_error(dMRRDM(rt, response, A = 0, b = 1.4,
                      t0 = list(0.2, 0.2, 0.2, 0.3), v = v, silent = TRUE),
               "t0 needs to be one value")
  expect_error(d(c(0.1, 0.2)), "gamma needs to be one value")
  expect_error(d(v. = lapply(1:4, function(i) matrix(1, 4, 2))),
               "one column per selection")
  tied <- rt
  tied[2, 2] <- tied[2, 1]
  expect_warning(out <- d(rt. = tied), "same RT")
  expect_equal(is.na(out), c(FALSE, TRUE, FALSE, FALSE))
})

# Drift rate rules of the choose_k paper as a drift_fun; v is the item values.
logistic <- function(v, i, racing, response, rt) {
  c(1.7, 1.2, 2.3)[i] / (1 + exp(-5 * (v - best_other(v, racing))))
}
normalized <- function(v, i, racing, response, rt) {
  1.2 * (1 + 2) / (1 + rowSums(v * racing)) * v
}
timed <- function(v, i, racing, response, rt) {
  1.5 * (1 + 0.3 * if (i == 1) 0 else rt[, i - 1] - 0.25) * v
}
by_value <- lapply(1:4, function(i) values[, i])

test_that("a drift_fun gives the rule models of the choose_k code", {
  # reference values from the choose_k analysis code: logistic competition
  # (tau = 5), normalization (vref = 1.2, s = 1) and time (v0 = 1.5, g = 0.3)
  stored <- list(
    c(-1.4395998641, -3.5862951918, -5.1112187254, -1.5851546448),
    c(-2.0797819550, -3.3214394681, -4.7965634147, -1.8373666218),
    c(-1.8653161726, -2.9503234117, -4.4401212731, -1.5232049795)
  )
  rules <- list(logistic, normalized, timed)
  for (i in 1:3) {
    ours <- log(dMRRDM(rt, response, A = 0, b = 1.4, t0 = 0.25, v = by_value,
                       drift_fun = rules[[i]], silent = TRUE))
    expect_equal(ours[1:3], stored[[i]][1:3], tolerance = 1e-8)
    # the fourth trial: see the first test of this file
    expect_equal(ours[4], stored[[i]][4], tolerance = 1e-4)
  }
})

test_that("a drift_fun is given the selections made so far, and no others", {
  seen <- list()
  competing <- function(v, i, racing, response, rt) {
    seen[[i]] <<- list(racing = racing, response = response, rt = rt)
    other <- best_other(v, racing)
    other[!is.finite(other)] <- 0
    v - 0.4 * other
  }
  # gamma is this rule
  expect_equal(
    dMRRDM(rt, response, A = 0, b = 1.4, t0 = 0.25, v = v,
           drift_fun = competing, silent = TRUE),
    d(0.4)
  )
  expect_true(all(is.na(seen[[1]]$response)) && all(seen[[1]]$racing))
  expect_equal(seen[[3]]$response, cbind(response[, 1:2], NA))
  expect_equal(seen[[3]]$rt, cbind(rt[, 1:2], NA))
  expect_equal(rowSums(seen[[3]]$racing), rep(2, 4))
  # the simulator gives it the simulated ones, with the non-decision time
  set.seed(1)
  sim <- rMRRDM(4, k = 3, A = 0, b = 1.4, t0 = 0.25, v = v,
                drift_fun = competing, silent = TRUE)
  expect_equal(unname(seen[[3]]$rt[, 1:2]),
               unname(as.matrix(sim[c("rt_1", "rt_2")])))
  expect_equal(unname(seen[[3]]$response[, 1:2]),
               unname(as.matrix(sim[c("response_1", "response_2")])))
  # and gamma is applied to what it returns
  expect_equal(
    dMRRDM(rt, response, A = 0, b = 1.4, t0 = 0.25, v = by_value,
           drift_fun = function(v, i, ...) c(1.7, 1.2, 2.3)[i] * v,
           gamma = 0.4, silent = TRUE),
    d(0.4)
  )
  expect_error(dMRRDM(rt, response, A = 0, b = 1.4, t0 = 0.25, v = by_value,
                      drift_fun = function(v, ...) v[, 1], silent = TRUE),
               "drift_fun needs to return a numeric matrix")
})

test_that("rMRRDM draws from the density of a drift_fun", {
  set.seed(1)
  n <- 2e5
  # uses the accumulators still racing and the RT before (st0 included)
  rule <- function(v, i, racing, response, rt) {
    v * (1 + 0.5 * if (i == 1) 0 else rt[, i - 1]) / (0.5 + rowSums(v * racing))
  }
  # uses the selection before: the next accumulator is cued
  cued <- function(v, i, racing, response, rt) {
    if (i == 1) v else v + 0.8 * (col(v) == response[, i - 1] + 1)
  }
  check <- function(...) {
    sim <- rMRRDM(n, k = 2, b = 1.1, t0 = 0.2, v = v3, silent = TRUE, ...)
    p <- window(function(rt, response) {
      dMRRDM(rt, response, b = 1.1, t0 = 0.2, v = v3, silent = TRUE, ...)
    }, rel.tol = 1e-4)
    expect_close(hit(sim), p, n)
  }
  check(A = 0, drift_fun = rule, st0 = 0.3)
  check(A = 0.4, drift_fun = cued, reset = 0)
})

test_that("the C++ recursion equals the one in R", {
  # diffusion_trial() is the reference and what RTMB records; without AD the
  # package runs diffusion_trials() in C++
  set.seed(7)
  n <- 60
  k <- 3
  n_v <- 4
  gap <- matrix(rexp(n * k, 2) + 0.01, n, k)
  gap[1:5, 2] <- 0.008
  time <- cbind(t(apply(gap, 1, cumsum)), 0)
  response <- t(replicate(n, sample(n_v, k)))
  made <- sample(0:k, n, replace = TRUE, prob = c(1, 2, 3, 6))
  censored <- made < k
  censored[made == k | (made > 0 & runif(n) < 0.3)] <- FALSE
  time[, k + 1] <- time[cbind(1:n, pmax(made, 1))] * (made > 0) +
    runif(n, 0.2, 1)
  drift <- array(rnorm(n * n_v * k, 1, 1.5), c(n, n_v, k))
  b <- matrix(runif(n * n_v, 1, 2), n, n_v)
  for (A in list(matrix(0, n, n_v), matrix(runif(n * n_v, 0.1, 0.9), n, n_v))) {
    in_r <- vapply(seq_len(n), function(row) {
      steps <- seq_len(made[row] + censored[row])
      until <- time[row, c(seq_len(made[row]), if (censored[row]) k + 1)]
      diffusion_trial(diff(c(0, until)),
                      c(response[row, seq_len(made[row])],
                        if (censored[row]) NA),
                      lapply(steps, function(i) drift[row, , i]),
                      A[row, ], b[row, ])
    }, 0)
    in_cpp <- diffusion_trials(time, response, made, censored,
                               as.vector(drift), A, b, QUAD_REACH,
                               QUAD_PER_SD, QUAD_NODES, START_NODES, legendre)
    use <- made + censored > 0
    expect_true(sum(use) > 50 && all(in_r[use] > 0))
    expect_equal(in_cpp[use], in_r[use], tolerance = 1e-10)
  }
  # an infinite drift rate gives NaN in both, not an error in R
  expect_true(is.nan(diffusion_trial(c(0.4, 0.3), 1:2,
                                     list(c(1, 1, -Inf), c(1, 1, 1)),
                                     c(0, 0, 0), c(1, 1, 1))))
  expect_true(is.nan(diffusion_trials(
    cbind(0.4, 0.7, 0.7), matrix(1:2, 1), 2L, FALSE, c(1, 1, -Inf, 1, 1, 1),
    matrix(0, 1, 3), matrix(1, 1, 3), QUAD_REACH, QUAD_PER_SD, QUAD_NODES,
    START_NODES, legendre
  )))
})
