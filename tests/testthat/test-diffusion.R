# The drift rate of an item is its value times a scaler that differs between
# the three selections.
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
    # the fourth trial has two selections 10 ms apart, which the fixed grid
    # of that code (100 nodes on [-10, b)) is too coarse for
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
  # a fourth accumulator with a strongly negative drift rate is never
  # selected and all but never finishes, so it leaves the density unchanged;
  # after 6 s it is about 36 below 0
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
  # with one selection the density is that of the RDM with those drift
  # rates (here all positive: rtdists lets no negative drift rate finish)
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
