test_that("mr_race() takes any accumulator: LBA with one selection is dLBA", {
  set.seed(1)
  rt <- runif(50, 0.3, 2)
  response <- sample(3, 50, TRUE)
  # drift rates that differ between trials, and a threshold per accumulator
  mean_v <- list(runif(50, 1, 2), runif(50, 0.5, 1.5), runif(50, 0, 1))
  b <- list(1, 1.2, 0.9)
  ours <- mr_race(
    rt, response,
    pars = list(A = 0.5, b = b, t0 = 0.2, mean_v = mean_v, sd_v = 0.3),
    drift = c("mean_v", "sd_v"),
    pdf = rtdists::dlba_norm, cdf = rtdists::plba_norm, silent = TRUE
  )
  theirs <- rtdists::dLBA(rt, response, A = 0.5, b = b, t0 = 0.2,
                          mean_v = mean_v, sd_v = 0.3, silent = TRUE)
  expect_equal(ours, theirs)
})

test_that("impossible trials and misshapen arguments are errors", {
  d <- function(rt, response, b = 1, v = c(1, 1, 1)) {
    dMRRDM(rbind(rt), rbind(response), A = 0, b = b, t0 = 0.1, v = v,
           silent = TRUE)
  }
  expect_error(d(c(0.5, 0.9), c(1, 1)), "selected only once")
  expect_error(d(c(0.9, 0.5), c(1, 2)), "cannot decrease")
  expect_error(d(c(0.5, 0.9), c(1, 4)), "up to number of accumulators")
  expect_error(d(c(0.5, 0.9), c(0, 2)), "must have value 1")
  expect_error(d(c(0.5, 0.9), c(1, 2), b = list(1, 1)), "b is a list")
  expect_error(d(0.5, 1, v = 1), "at least two accumulators")
  # one non-decision time per trial, not one per accumulator as in rtdists
  expect_error(dMRRDM(0.5, 1, A = 0, b = 1, t0 = list(0.1, 0.1, 0.2),
                      v = c(1, 1, 1), silent = TRUE),
               "t0 needs to be one value")
  expect_error(rMRLBA(5, k = 2, A = 0.5, b = 1, t0 = list(0.1, 0.2),
                      mean_v = c(1, 1), sd_v = 1, silent = TRUE),
               "t0 needs to be one value")
  expect_error(rMRRDM(5, k = 4, A = 0, b = 1, t0 = 0.1, v = c(1, 1, 1),
                      silent = TRUE), "k needs to be")
  expect_error(rMRRDM(5, k = 2, A = 2, b = 1, t0 = 0.1, v = c(1, 1, 1),
                      silent = TRUE), "b cannot be smaller than A")
})

test_that("the number of accumulators is reported as in rtdists", {
  expect_message(dMRRDM(0.5, 1, A = 0, b = 1, t0 = 0.1, v = c(1, 1, 1)),
                 "Results based on 3 accumulators/drift rates.")
})
