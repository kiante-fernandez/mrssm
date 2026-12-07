# The drift rate parameters of each distribution, for three accumulators.
drifts <- list(
  norm = list(mean_v = c(1.2, 1.0, 0.8), sd_v = 0.3),
  gamma = list(shape_v = c(3, 2, 1.5), rate_v = 2),
  frechet = list(shape_v = c(3, 2.5, 2), scale_v = c(1, 0.9, 0.8)),
  lnorm = list(meanlog_v = c(0.2, 0, -0.2), sdlog_v = 0.4)
)

test_that("with one selection dMRLBA is rtdists::dLBA", {
  set.seed(1)
  rt <- runif(40, 0.3, 2)
  response <- sample(3, 40, TRUE)
  for (distribution in names(drifts)) {
    args <- c(list(A = 0.5, b = list(1, 1.2, 0.9), t0 = 0.2,
                   distribution = distribution, silent = TRUE),
              drifts[[distribution]])
    expect_equal(do.call(dMRLBA, c(list(rt, response), args)),
                 do.call(rtdists::dLBA, c(list(rt, response), args)),
                 info = distribution)
  }
  # trialwise drift rates, the scale of the gamma, and args.dist
  mean_v <- list(runif(40, 1, 2), runif(40, 0.5, 1.5), runif(40, 0, 1))
  expect_equal(
    dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2, mean_v = mean_v,
           sd_v = 0.5, args.dist = list(posdrift = FALSE), silent = TRUE),
    rtdists::dLBA(rt, response, A = 0.5, b = 1, t0 = 0.2, mean_v = mean_v,
                  sd_v = 0.5, args.dist = list(posdrift = FALSE),
                  silent = TRUE)
  )
  expect_equal(
    dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2, shape_v = c(3, 2, 1.5),
           scale_v = 0.5, distribution = "gamma", silent = TRUE),
    dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2, shape_v = c(3, 2, 1.5),
           rate_v = 2, distribution = "gamma", silent = TRUE)
  )
})

test_that("rMRLBA draws from the density of dMRLBA", {
  set.seed(1)
  n <- 2e5
  se <- function(p) sqrt(p * (1 - p) / n)
  for (distribution in names(drifts)) {
    args <- c(list(A = 0.5, b = 1, t0 = 0.2, distribution = distribution,
                   silent = TRUE), drifts[[distribution]])
    sim <- do.call(rMRLBA, c(list(n, k = 2), args))
    # the first selection is the LBA
    p <- do.call(rtdists::pLBA, c(list(0.9, 1), args))
    expect_lt(abs(mean(sim$rt_1 <= 0.9 & sim$response_1 == 1) - p),
              4 * se(p))
    # accumulator 1 first by RT 0.9, accumulator 2 second within 0.5 s
    f <- function(rt_1, rt_2) {
      do.call(dMRLBA, c(list(cbind(rt_1, rt_2),
                             cbind(rep(1, length(rt_2)), 2)), args))
    }
    inner <- function(rt_1) {
      vapply(rt_1, function(x) {
        integrate(function(y) f(x, y), x, x + 0.5, rel.tol = 1e-5)$value
      }, 0)
    }
    p <- integrate(inner, 0.2, 0.9, rel.tol = 1e-5)$value
    hit <- sim$response_1 == 1 & sim$response_2 == 2 & sim$rt_1 <= 0.9 &
      sim$rt_2 - sim$rt_1 <= 0.5
    expect_lt(abs(mean(hit, na.rm = TRUE) - p), 4 * se(p))
  }
})

test_that("drift rates that are not positive never finish", {
  set.seed(1)
  sim <- rMRLBA(2000, k = 2, A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, -1),
                sd_v = 0.5, args.dist = list(posdrift = FALSE),
                silent = TRUE)
  expect_true(anyNA(sim$rt_2))
  expect_equal(is.na(sim$rt_2), is.na(sim$response_2))
  # with posdrift (the default) every drift rate is positive
  sim <- rMRLBA(2000, k = 2, A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, -1),
                sd_v = 0.5, silent = TRUE)
  expect_false(anyNA(sim))
})

test_that("the drift rate parameters are checked as in rtdists", {
  expect_error(dMRLBA(0.5, 1, A = 0.5, b = 1, t0 = 0.2, c(1, 1), 0.3),
               "need to be named")
  expect_error(dMRLBA(0.5, 1, A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, 1)),
               "mean_v and sd_v need to be passed")
  expect_error(rMRLBA(5, k = 1, A = 0.5, b = 1, t0 = 0.2, shape_v = c(1, 1),
                      distribution = "gamma"),
               "shape_v and rate_v need to be passed")
  expect_error(rMRLBA(5, k = 1, A = 2, b = 1, t0 = 0.2, mean_v = c(1, 1),
                      sd_v = 1, silent = TRUE), "b cannot be smaller than A")
  # an argument the LBA does not have is not silently dropped
  expect_error(dMRLBA(0.5, 1, A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, 1),
                      sd_v = 1, gamma = 0.5), "unused argument: gamma")
})
