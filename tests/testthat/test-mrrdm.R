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
  # the first passage at a drift of -0.5 is the Wald of 0.5, scaled by
  # exp(2 v b) = exp(-1)
  t <- c(0.3, 0.7, 1.5)
  expect_equal(
    dMRRDM(t + 0.1, rep(2, 3), A = 0, b = 1, t0 = 0.1, v = c(1.5, -0.5),
           silent = TRUE),
    exp(-1) * rtdists::dwald(t, A = 0, b = 1, t0 = 0, v = 0.5) *
      (1 - rtdists::pwald(t, A = 0, b = 1, t0 = 0, v = 1.5))
  )
  # the probability that accumulator acc is selected first
  first <- function(acc, A, v) {
    integrate(function(t) {
      dMRRDM(t, rep(acc, length(t)), A = A, b = 1, t0 = 0.1, v = v,
             silent = TRUE)
    }, 0.1, Inf)$value
  }
  expect_equal(first(1, 0, c(-0.5, -40)), exp(-1), tolerance = 1e-6)
  # the simulator agrees: from a start uniform in [0, A], accumulator 2
  # finishes with probability (exp(2 v b) - exp(2 v (b - A))) / (2 v A)
  set.seed(1)
  n <- 2e4
  A <- 0.5
  v <- -0.5
  sim <- rMRRDM(n, k = 2, A = A, b = 1, t0 = 0.1, v = c(1.5, v), silent = TRUE)
  expect_close(mean(sim$response_1 == 2), first(2, A, c(1.5, v)), n)
  expect_close(mean(is.na(sim$rt_2)),
               1 - (exp(2 * v) - exp(2 * v * (1 - A))) / (2 * v * A), n)
  # one convention on every path: gamma = 0 and gamma = c(0, 0) agree, also
  # where accumulator 4 (v = -0.5) is selected
  d <- function(gamma) {
    dMRRDM(rt[1:2, 1:2], response[1:2, 1:2], A = 0, b = 1, t0 = 0.2,
           v = c(1.5, 1, 0.8, -0.5), gamma = gamma, silent = TRUE)
  }
  expect_equal(d(0), d(c(0, 0)))
})

test_that("an NA or -Inf drift rate with a start interval does not stop", {
  d <- function(v) {
    # trial 1 selects accumulators 1 to 3
    dMRRDM(rt[1, , drop = FALSE], response[1, , drop = FALSE], A = 0.5,
           b = 1, t0 = 0.2, v = v, silent = TRUE)
  }
  expect_true(is.na(d(c(1.5, 1, 0.8, NA))))
  # an accumulator at -Inf never finishes: the race without it
  expect_equal(d(c(1.5, 1, 0.8, -Inf)), d(c(1.5, 1, 0.8)))
})
