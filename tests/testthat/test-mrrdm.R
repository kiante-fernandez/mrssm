# Four trials of choosing 3 of 4 items, with drift rate 1.7 x value.
values <- rbind(c(.9, .6, .4, .2), c(.3, .8, .5, .7),
                c(.55, .45, .95, .15), c(.25, .35, .65, .85))
response <- rbind(c(1, 2, 3), c(2, 4, 1), c(3, 1, 4), c(4, 3, 2))
rt <- rbind(c(.62, .95, 1.40), c(.71, .88, 1.93),
            c(.55, 1.20, 2.60), c(.80, .81, 1.10))
v_trial <- lapply(1:4, function(i) 1.7 * values[, i])
v3 <- c(1.2, 0.8, 0.5)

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

test_that("an accumulator with a negative drift rate never finishes", {
  set.seed(1)
  sim <- rMRRDM(100, k = 3, A = 0.2, b = 1, t0 = 0.1, v = c(2, 1, -1),
                silent = TRUE)
  expect_true(all(is.na(sim$rt_3) & is.na(sim$response_3)))
  expect_true(all(sim$response_1 %in% 1:2 & sim$response_2 %in% 1:2))
  # and has density 0 when selected
  expect_equal(dMRRDM(cbind(0.5, 0.9), cbind(1, 3), A = 0.2, b = 1, t0 = 0.1,
                      v = c(2, 1, -1), silent = TRUE), 0)
})
