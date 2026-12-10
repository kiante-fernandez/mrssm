test_that("dMRRDM equals the closed-form likelihood of the choose_k code", {
  # reference values from the choose_k analysis code (b = 1.4, t0 = 0.25)
  stored <- c(-1.7239796915, -2.8394661592, -4.2436989126, -1.3366377626)
  ours <- dMRRDM(rt, response, A = 0, b = 1.4, t0 = 0.25, v = v_trial,
                 silent = TRUE)
  expect_equal(log(ours), stored, tolerance = 1e-9)
})

test_that("with one selection dMRRDM is rtdists::dRDM", {
  set.seed(1)
  rt1 <- runif(50, 0.3, 2)
  r1 <- sample(3, 50, TRUE)
  v <- list(runif(50, 1, 2), runif(50, 0.5, 1.5), runif(50, 0, 1))
  b <- list(1.1, 1.3, 1)
  expect_equal(
    dMRRDM(rt1, r1, A = 0.4, b = b, t0 = 0.2, v = v, s = 0.9, silent = TRUE),
    rtdists::dRDM(rt1, r1, A = 0.4, b = b, t0 = 0.2, v = v, s = 0.9,
                  silent = TRUE)
  )
})

test_that("the forms of the arguments agree", {
  d <- dMRRDM(rt, response, A = 0.3, b = 1.4, t0 = 0.25, v = c(v3, 0.5),
              silent = TRUE)
  # per-accumulator lists, trialwise vectors, and a data frame
  wide <- data.frame(rt, response)
  names(wide) <- c(paste0("rt_", 1:3), paste0("response_", 1:3))
  expect_equal(
    dMRRDM(wide, A = as.list(rep(0.3, 4)), b = rep(1.4, 4), t0 = 0.25,
           v = lapply(c(v3, 0.5), rep, 4), silent = TRUE),
    d
  )
  # the data frame of rtdists, one selection per trial
  one <- data.frame(rt = rt[, 1], response = response[, 1])
  expect_equal(
    dMRRDM(one, A = 0.3, b = 1.4, t0 = 0.25, v = c(v3, 0.5), silent = TRUE),
    rtdists::dRDM(one, A = 0.3, b = 1.4, t0 = 0.25, v = c(v3, 0.5),
                  silent = TRUE)
  )
})

test_that("a trial whose first RT is not after t0 has density 0", {
  d <- dMRRDM(rt, response, A = 0, b = 1.4, t0 = c(0.25, 0.71, 0.25, 0.9),
              v = v_trial, silent = TRUE)
  expect_equal(d[c(2, 4)], c(0, 0))
  expect_true(all(d[c(1, 3)] > 0))
})

test_that("rMRRDM draws from the density of dMRRDM", {
  set.seed(1)
  n <- 2e5
  sim <- rMRRDM(n, k = 2, A = 0.4, b = 1.1, t0 = 0.2, v = v3, silent = TRUE)
  # the order 1 then 2, at any RTs
  p <- window(function(rt, response) {
    dMRRDM(rt, response, A = 0.4, b = 1.1, t0 = 0.2, v = v3, silent = TRUE)
  }, by = Inf, within = Inf)
  expect_close(hit(sim, by = Inf, within = Inf), p, n)

  # the first selection is the racing diffusion model
  p <- rtdists::pRDM(0.8, 1, A = 0.4, b = 1.1, t0 = 0.2, v = v3,
                     silent = TRUE)
  expect_close(mean(sim$rt_1 <= 0.8 & sim$response_1 == 1), p, n)
})

test_that("a negative drift rate finishes with probability exp(2vb)", {
  # one selection by accumulator 2 (v = -0.5) against accumulator 1
  # (v = 1.5): f_2(t) S_1(t), with the first-passage density and survival of
  # a diffusion from 0 to b
  f <- function(t, v, b) b / sqrt(2 * pi * t^3) * exp(-(b - v * t)^2 / (2 * t))
  S <- function(t, v, b) {
    pnorm((b - v * t) / sqrt(t)) -
      exp(2 * v * b) * pnorm(-(b + v * t) / sqrt(t))
  }
  t <- c(0.3, 0.7, 1.5)
  expect_equal(
    dMRRDM(t + 0.1, rep(2, 3), A = 0, b = 1, t0 = 0.1, v = c(1.5, -0.5),
           silent = TRUE),
    f(t, -0.5, 1) * S(t, 1.5, 1)
  )
  # alone, it finishes with probability exp(2 v b) = exp(-1)
  alone <- function(t) {
    dMRRDM(t + 0.1, rep(1, length(t)), A = 0, b = 1, t0 = 0.1,
           v = c(-0.5, -40), silent = TRUE)
  }
  expect_equal(integrate(alone, 0, Inf)$value, exp(-1), tolerance = 1e-6)
  # the simulator agrees, with and without a start interval
  set.seed(1)
  n <- 2e5
  for (A in c(0, 0.5)) {
    sim <- rMRRDM(n, k = 2, A = A, b = 1, t0 = 0.1, v = c(1.5, -0.5),
                  silent = TRUE)
    second_first <- function(t) {
      dMRRDM(t, rep(2, length(t)), A = A, b = 1, t0 = 0.1, v = c(1.5, -0.5),
             silent = TRUE)
    }
    p <- integrate(second_first, 0.1, Inf)$value
    expect_close(mean(sim$response_1 == 2), p, n)
    # the second selection is NA when accumulator 2 never finishes, which
    # from a start uniform in [0, A] has probability 1 minus the average of
    # exp(2 v (b - x0))
    v <- -0.5
    finishes <- if (A == 0) exp(2 * v) else
      (exp(2 * v) - exp(2 * v * (1 - A))) / (2 * v * A)
    expect_close(mean(is.na(sim$rt_2)), 1 - finishes, n)
  }
  # one convention on every path: gamma = 0 and gamma = c(0, 0) agree
  rt2 <- rbind(c(0.62, 0.95), c(0.71, 0.88))
  response2 <- rbind(c(1, 2), c(2, 1))
  d <- function(gamma) {
    dMRRDM(rt2, response2, A = 0, b = 1, t0 = 0.2, v = c(1.5, 1, -0.5),
           gamma = gamma, silent = TRUE)
  }
  expect_equal(d(0), d(c(0, 0)))
})
