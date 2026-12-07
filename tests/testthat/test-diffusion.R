# Four trials of choosing 3 of 4 items. The drift rate of an item is its
# value times a scaler that differs between the three selections.
values <- rbind(c(.9, .6, .4, .2), c(.3, .8, .5, .7),
                c(.55, .45, .95, .15), c(.25, .35, .65, .85))
response <- rbind(c(1, 2, 3), c(2, 4, 1), c(3, 1, 4), c(4, 3, 2))
rt <- rbind(c(.62, .95, 1.40), c(.71, .88, 1.93),
            c(.55, 1.20, 2.60), c(.80, .81, 1.10))
v <- lapply(1:4, function(i) outer(values[, i], c(1.7, 1.2, 2.3)))
d <- function(gamma = 0, rt. = rt, v. = v) {
  dMRRDM(rt., response, A = 0, b = 1.4, t0 = 0.25, v = v., gamma = gamma,
         silent = TRUE)
}

test_that("dMRRDM equals the quadrature likelihood of the choose_k code", {
  # trial_log_likelihood() and, for gamma, trial_ll_drifts() with the HYB and
  # DEPLIN drifts of choose_k (core/mrssm_likelihood.R, mrssm_accounts.R)
  stored <- list(
    c(-1.7519891494, -3.0524385911, -4.4115691119, -1.2634544637),
    c(-2.3865724578, -3.6517313089, -5.0110573371, -2.2890479605),
    c(-4.1117524241, -5.9613775949, -7.1331303761, -4.8311615492)
  )
  expect_equal(log(d(0)), stored[[1]], tolerance = 1e-8)
  expect_equal(log(d(0.4)), stored[[2]], tolerance = 1e-8)
  expect_equal(log(d(1)), stored[[3]], tolerance = 1e-8)
})

test_that("drift rates that do not change give the closed-form density", {
  same <- lapply(1:4, function(i) outer(1.7 * values[, i], c(1, 1, 1)))
  closed <- dMRRDM(rt, response, A = 0, b = 1.4, t0 = 0.25,
                   v = lapply(1:4, function(i) 1.7 * values[, i]),
                   silent = TRUE)
  expect_equal(d(v. = same), closed, tolerance = 1e-4)
  # one row for all trials, and one gamma per selection
  one_row <- lapply(c(2, 1.5, 1, 0.5), function(x) matrix(x * 1:3, 1))
  all_rows <- lapply(c(2, 1.5, 1, 0.5), function(x) outer(rep(x, 4), 1:3))
  expect_equal(d(c(0.3, 0.3, 0.3), v. = one_row), d(0.3, v. = all_rows))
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
  base <- list(matrix(c(1.6, 1.0), 1), matrix(c(1.1, 1.4), 1),
               matrix(c(0.7, 0.9), 1))
  sim <- rMRRDM(n, k = 2, A = 0, b = 1.2, t0 = 0.2, v = base, gamma = 0.5,
                silent = TRUE)
  # probability that accumulator 1 is selected first, by RT 0.9, and
  # accumulator 2 second, within 0.6 s: the density integrated over the RTs
  f <- function(rt_1, rt_2) {
    dMRRDM(cbind(rt_1, rt_2), cbind(rep(1, length(rt_2)), 2), A = 0, b = 1.2,
           t0 = 0.2, v = base, gamma = 0.5, silent = TRUE)
  }
  inner <- function(rt_1) {
    vapply(rt_1, function(x) {
      integrate(function(y) f(x, y), x, x + 0.6, rel.tol = 1e-4)$value
    }, 0)
  }
  p <- integrate(inner, 0.2, 0.9, rel.tol = 1e-4)$value
  hit <- sim$response_1 == 1 & sim$response_2 == 2 & sim$rt_1 <= 0.9 &
    sim$rt_2 - sim$rt_1 <= 0.6
  expect_lt(abs(mean(hit) - p), 4 * sqrt(p * (1 - p) / n))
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
  expect_error(dMRRDM(rt, response, A = 0.2, b = 1.4, t0 = 0.25, v = v,
                      silent = TRUE), "A needs to be 0")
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
