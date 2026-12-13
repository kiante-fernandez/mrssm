# The drift rate parameters of each distribution, for three accumulators.
drifts <- list(
  norm = list(mean_v = c(1.2, 1.0, 0.8), sd_v = 0.3),
  gamma = list(shape_v = c(3, 2, 1.5), rate_v = 2),
  frechet = list(shape_v = c(3, 2.5, 2), scale_v = c(1, 0.9, 0.8)),
  lnorm = list(meanlog_v = c(0.2, 0, -0.2), sdlog_v = 0.4)
)

test_that("with one selection dMRLBA is rtdists::dLBA", {
  skip_if_not_installed("rtdists")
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
  skip_if_not_installed("rtdists")
  set.seed(1)
  n <- 2e5
  for (distribution in names(drifts)) {
    args <- c(list(A = 0.5, b = 1, t0 = 0.2, distribution = distribution,
                   silent = TRUE), drifts[[distribution]])
    sim <- do.call(rMRLBA, c(list(n, k = 2), args))
    # the first selection is the LBA
    p <- do.call(rtdists::pLBA, c(list(0.9, 1), args))
    expect_close(mean(sim$rt_1 <= 0.9 & sim$response_1 == 1), p, n)
    p <- window(function(rt, response) {
      do.call(dMRLBA, c(list(rt, response), args))
    }, within = 0.5)
    expect_close(hit(sim, within = 0.5), p, n)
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
                      sd_v = 1, shape_v = 2), "unused argument: shape_v")
})

test_that("a truncated drift rate far below 0 is drawn above 0", {
  set.seed(1)
  # the share of the normal above 0 underflows for a mean of -50
  sim <- rMRLBA(200, k = 2, A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, -50),
                sd_v = 1, silent = TRUE)
  expect_true(all(sim$response_1 == 1))
  expect_true(all(sim$rt_2 > 1, na.rm = TRUE))
})

# Drift rates that change between selections.

# A rule of one's own: the later drift rates fall with the time taken so far.
slower <- function(v, i, racing, response, rt) {
  if (i == 1) v else v - 1.5 * rt[, i - 1]
}
changes <- list(
  gamma = list(A = 0.5, b = 1, mean_v = c(1.6, 1.2, 0.9), sd_v = 0.6,
               gamma = 0.6),
  each_gamma = list(A = 0.5, b = 1, mean_v = c(1.6, 1.2, 0.9),
                    sd_v = c(0.6, 0.4, 0.8), gamma = c(0.2, 0.8),
                    args.dist = list(posdrift = FALSE)),
  no_start_interval = list(A = 0, b = 1, mean_v = c(1.6, 1.2, 0.9),
                           sd_v = 0.6, gamma = 0.6),
  per_selection = list(A = 0.5, b = list(1, 1.2, 0.9), mean_v = v_changing,
                       sd_v = 0.5),
  rises = list(A = 0.4, b = 1, sd_v = 0.5,
               mean_v = list(1.5, matrix(c(0.2, 3), 1), 0.8),
               args.dist = list(posdrift = FALSE)),
  drift_fun = list(A = 0.5, b = 1, mean_v = c(1.6, 1.4, 0.9), sd_v = 0.6,
                   drift_fun = slower),
  st0 = list(A = 0.5, b = 1, mean_v = c(1.6, 1.2, 0.9), sd_v = 0.6,
             gamma = 0.6, st0 = 0.2),
  reset = list(A = 0.5, b = 1, mean_v = c(1.6, 1.2, 0.9), sd_v = 0.6,
               gamma = 0.6, reset = 0.2),
  reset_per_selection = list(
    A = 0.5, b = 1, mean_v = v_changing, reset = 0,
    sd_v = list(0.5, matrix(c(0.4, 0.8), 1), 0.5)
  )
)

test_that("drift rates that do not change give the density without them", {
  set.seed(1)
  sim <- rMRLBA(60, k = 3, A = 0.5, b = 1, t0 = 0.2,
                mean_v = c(1.2, 1, 0.8, 0.6), sd_v = 0.5, silent = TRUE)
  sim[1:10, c("rt_3", "response_3")] <- NA
  sim[1:3, c("rt_2", "response_2")] <- NA
  mean_v <- c(1.2, 1, 0.8, 0.6)
  same <- lapply(mean_v, matrix, nrow = 1, ncol = 3)
  for (args in list(list(A = 0.5), list(A = 0.5, deadline = 6),
                    list(A = 0), list(A = 0, deadline = 6),
                    list(A = 0.5, args.dist = list(posdrift = FALSE)),
                    list(A = 0, args.dist = list(posdrift = FALSE)),
                    list(A = 0.5, st0 = 0.1))) {
    args <- c(list(sim, b = list(1, 1.1, 0.9, 1), t0 = 0.2,
                   sd_v = c(0.5, 0.4, 0.6, 0.5), silent = TRUE), args)
    expect_equal(do.call(dMRLBA, c(args, list(mean_v = same))),
                 do.call(dMRLBA, c(args, list(mean_v = mean_v))))
    expect_equal(do.call(dMRLBA, c(args, list(mean_v = mean_v,
                                              drift_fun = function(v, ...) v))),
                 do.call(dMRLBA, c(args, list(mean_v = mean_v))))
  }
})

test_that("an accumulator whose mean drift rate changes has this density", {
  # mean drift rates 1.5, -0.5 and 2.5, changing at 0.3 and 0.5
  rate <- cbind(1.5, -0.5, 2.5)
  for (lambda in c(-Inf, -1.5)) {
    surv <- function(t) {
      tt <- cbind(0.3, 0.5, t)
      moved <- kept_moved(tt, rate)
      not_yet <- function(x) {
        vapply(x, function(x) {
          max(stats::pnorm(min((1 - x - moved) / (0.7 * tt))) -
                stats::pnorm(lambda / 0.7), 0)
        }, 0)
      }
      integrate(not_yet, 0, 0.6, rel.tol = 1e-10)$value / 0.6 /
        stats::pnorm(-lambda / 0.7)
    }
    tt <- cbind(0.3, 0.5, 0.9)
    expect_equal(kept_surv(tt, rate, 0.6, 1, 0.7, lambda), surv(0.9),
                 tolerance = 1e-8)
    expect_equal(kept_pdf(tt, rate, 0.6, 1, 0.7, lambda),
                 (surv(0.9 - 1e-5) - surv(0.9 + 1e-5)) / 2e-5,
                 tolerance = 1e-6)
  }
})

test_that("rMRLBA draws from the density of dMRLBA when drift rates change", {
  skip_on_cran()
  set.seed(1)
  n <- 2e5
  for (case in names(changes)) {
    args <- c(changes[[case]], list(t0 = 0.2, silent = TRUE))
    sim <- do.call(rMRLBA, c(list(n, k = 2), args))
    p <- window(function(rt, response) {
      do.call(dMRLBA, c(list(rt, response), args))
    })
    expect_close(hit(sim), p, n)
  }
})

test_that("a deadline works with drift rates that change", {
  set.seed(1)
  n <- 2e5
  args <- list(A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, 0.8, 0.6), sd_v = 0.6,
               gamma = 0.6, args.dist = list(posdrift = FALSE),
               silent = TRUE)
  sim <- do.call(rMRLBA, c(list(n, k = 2), args))
  none <- matrix(NA_real_, 1, 2)
  expect_close(mean(is.na(sim$rt_1) | sim$rt_1 > 1.5),
               do.call(dMRLBA, c(list(none, none, deadline = 1.5), args)), n)
  # accumulator 1 by 0.9, and no other by 2
  p <- integrate(function(rt_1) {
    do.call(dMRLBA, c(list(cbind(rt_1, NA), cbind(rep(1, length(rt_1)), NA),
                           deadline = 2), args))
  }, 0.2, 0.9)$value
  expect_close(mean(!is.na(sim$rt_1) & sim$response_1 == 1 &
                      sim$rt_1 <= 0.9 & (is.na(sim$rt_2) | sim$rt_2 > 2)),
               p, n)
})

test_that("drift rates that change are checked", {
  rt <- cbind(0.6, 0.9)
  response <- cbind(1, 2)
  expect_error(dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2,
                      shape_v = c(2, 1, 1), rate_v = 1, gamma = 0.5,
                      distribution = "gamma"),
               "gamma and drift_fun need distribution")
  expect_error(rMRLBA(5, k = 2, A = 0.5, b = 1, t0 = 0.2,
                      meanlog_v = c(0, 0, 0), sdlog_v = 1,
                      drift_fun = slower, distribution = "lnorm"),
               "gamma and drift_fun need distribution")
  expect_error(dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2,
                      mean_v = c(1, 1, 1), gamma = 0.5, silent = TRUE,
                      sd_v = list(1, matrix(c(1, 2), 1), 1)),
               "sd_v cannot change between selections without reset")
  expect_error(dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2,
                      mean_v = c(1, 1, 1), sd_v = 1, gamma = 0.5,
                      args.dist = list(robust = TRUE), silent = TRUE),
               "args.dist can only hold posdrift")
  expect_error(dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2,
                      meanlog_v = c(0, 0, 0), sdlog_v = 1,
                      distribution = "lnorm", args.dist = list(robust = TRUE),
                      silent = TRUE), "args.dist can only hold posdrift")
  expect_error(dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.2,
                      mean_v = c(1, 1, 1), sd_v = 1, gamma = c(0.1, 0.2, 0.3),
                      silent = TRUE), "one value per selection")
  # two selections at the same RT
  expect_warning(
    out <- dMRLBA(rbind(rt, c(0.6, 0.6)), rbind(response, response),
                  A = 0.5, b = 1, t0 = 0.2, mean_v = c(1, 1, 1), sd_v = 1,
                  gamma = 0.5, silent = TRUE),
    "two selections at the same RT"
  )
  expect_equal(is.na(out), c(FALSE, TRUE))
  # nothing happens before t0
  expect_equal(dMRLBA(rt, response, A = 0.5, b = 1, t0 = 0.7,
                      mean_v = c(1, 1, 1), sd_v = 1, gamma = 0.5,
                      silent = TRUE), 0)
})
