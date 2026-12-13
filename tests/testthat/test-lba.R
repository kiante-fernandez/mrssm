# The finishing time of one LBA accumulator. `above(v)` is the probability
# that the drift rate is above v: an accumulator that starts at x has
# finished by t if its drift rate is at least (b - x) / t.
finished <- function(t, A, b, above) {
  if (A == 0) {
    return(above(b / t))
  }
  integrate(function(x) above((b - x) / t), 0, A, rel.tol = 1e-11)$value / A
}

above <- list(
  norm = function(v) stats::pnorm(v, 0.6, 0.5, lower.tail = FALSE),
  posdrift = function(v) {
    stats::pnorm(v, 0.6, 0.5, lower.tail = FALSE) / stats::pnorm(0.6 / 0.5)
  },
  gamma = function(v) stats::pgamma(v, 3, 2, lower.tail = FALSE),
  frechet = function(v) 1 - exp(-v^(-3)),
  heavy = function(v) 1 - exp(-(v / 1.5)^(-0.8)),
  lnorm = function(v) stats::plnorm(v, 0.1, 0.4, lower.tail = FALSE)
)
pars <- list(
  norm = list(mean_v = 0.6, sd_v = 0.5),
  posdrift = list(mean_v = 0.6, sd_v = 0.5),
  gamma = list(shape_v = 3, rate_v = 2),
  frechet = list(shape_v = 3, scale_v = 1),
  # a Frechet drift rate without a mean
  heavy = list(shape_v = 0.8, scale_v = 1.5),
  lnorm = list(meanlog_v = 0.1, sdlog_v = 0.4)
)
accumulators <- list(
  norm = lba_accumulator("norm"), posdrift = lba_accumulator("norm", TRUE),
  gamma = lba_accumulator("gamma"), frechet = lba_accumulator("frechet"),
  heavy = lba_accumulator("frechet"), lnorm = lba_accumulator("lnorm")
)

test_that("the LBA functions are those of the model", {
  # with and without a start interval, A = b, and long after every
  # accumulator has finished
  t <- c(0.3, 0.6, 1, 2, 10, 100, 1000)
  for (case in names(pars)) {
    for (A in c(0.5, 0, 1)) {
      args <- c(list(t + 0.1, A = A, b = 1, t0 = 0.1), pars[[case]])
      true <- vapply(t, finished, 0, A = A, b = 1, above = above[[case]])
      expect_equal(do.call(accumulators[[case]]$cdf, args), true,
                   tolerance = 1e-8, info = paste(case, A))
      slope <- vapply(t[1:4], function(t) {
        (finished(t + 1e-5, A, 1, above[[case]]) -
           finished(t - 1e-5, A, 1, above[[case]])) / 2e-5
      }, 0)
      expect_equal(do.call(accumulators[[case]]$pdf, args)[1:4], slope,
                   tolerance = 1e-6, info = paste(case, A))
    }
  }
})

test_that("the LBA functions are those of rtdists", {
  skip_if_not_installed("rtdists")
  set.seed(1)
  n <- 50
  rt <- runif(n, 0.15, 3)
  b <- runif(n, 0.5, 2)
  theirs <- list(
    norm = list(rtdists::dlba_norm, rtdists::plba_norm, posdrift = FALSE),
    posdrift = list(rtdists::dlba_norm, rtdists::plba_norm),
    gamma = list(rtdists::dlba_gamma, rtdists::plba_gamma),
    frechet = list(rtdists::dlba_frechet, rtdists::plba_frechet),
    lnorm = list(rtdists::dlba_lnorm, rtdists::plba_lnorm)
  )
  drift <- list(
    norm = list(mean_v = runif(n, -1, 3), sd_v = runif(n, 0.2, 1.5)),
    gamma = list(shape_v = runif(n, 0.5, 5), rate_v = runif(n, 0.5, 4)),
    frechet = list(shape_v = runif(n, 1.2, 5), scale_v = runif(n, 0.3, 3)),
    lnorm = list(meanlog_v = runif(n, -1, 1), sdlog_v = runif(n, 0.2, 1))
  )
  drift$posdrift <- drift$norm
  for (case in names(theirs)) {
    # rtdists::plba_norm() is wrong for A = 0 without posdrift
    for (A in list(b * runif(n, 0.05, 0.95), if (case != "norm") 0)) {
      if (is.null(A)) next
      args <- c(list(rt, A = A, b = b, t0 = 0.1), drift[[case]])
      rtdists_args <- c(args, theirs[[case]][-(1:2)])
      expect_equal(do.call(accumulators[[case]]$pdf, args),
                   do.call(theirs[[case]][[1]], rtdists_args),
                   tolerance = 1e-7, info = case)
      ours <- do.call(accumulators[[case]]$cdf, args)
      cdf <- do.call(theirs[[case]][[2]], rtdists_args)
      # rtdists::plba_frechet() is 0 once an accumulator is sure to have
      # finished
      wrong <- case == "frechet" & cdf == 0 & ours > 0.999
      expect_equal(ours[!wrong], cdf[!wrong], tolerance = 1e-7, info = case)
    }
  }
})

test_that("nothing has finished by t0", {
  for (case in names(pars)) {
    args <- c(list(c(0.1, 0.2), A = 0.5, b = 1, t0 = 0.2), pars[[case]])
    expect_equal(do.call(accumulators[[case]]$pdf, args), c(0, 0))
    expect_equal(do.call(accumulators[[case]]$cdf, args), c(0, 0))
  }
})

test_that("args.dist takes posdrift only, for a normal drift rate", {
  expect_true(lba_posdrift(list(), "norm"))
  expect_false(lba_posdrift(list(posdrift = FALSE), "norm"))
  expect_false(lba_posdrift(list(), "gamma"))
  expect_error(lba_posdrift(list(robust = TRUE), "norm"),
               "args.dist can only hold posdrift")
  expect_error(dMRLBA(0.5, 1, A = 0.5, b = 1, t0 = 0.2, meanlog_v = c(0, 0),
                      sdlog_v = 1, distribution = "lnorm",
                      args.dist = list(posdrift = FALSE), silent = TRUE),
               "args.dist can only hold posdrift")
})
