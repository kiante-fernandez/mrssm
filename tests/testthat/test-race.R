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
  # one non-decision time per trial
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

# Fifty trials of three selections among four accumulators.
set.seed(3)
v4 <- c(1.2, 0.8, 0.5, 0.9)
sim <- rMRRDM(50, k = 3, A = 0.4, b = 1.1, t0 = 0.2, v = v4, silent = TRUE)
rt50 <- as.matrix(sim[1:3])
response50 <- as.matrix(sim[4:6])
by_selection <- lapply(v4, function(x) matrix(x * c(1, 0.8, 1.3), 1))
# the models of the package, as functions of the data
models <- list(
  stationary = function(...) {
    dMRRDM(..., A = 0.4, b = 1.1, t0 = 0.2, v = v4, silent = TRUE)
  },
  changing = function(...) {
    dMRRDM(..., A = 0.4, b = 1.1, t0 = 0.2, v = v4, gamma = 0.3,
           silent = TRUE)
  },
  reset = function(...) {
    dMRRDM(..., A = 0.4, b = 1.1, t0 = 0.2, v = v4, reset = 0.2,
           silent = TRUE)
  },
  changing_reset = function(rt, ...) {
    # as many drift rates as the data have selections
    v <- lapply(by_selection, function(x) x[, seq_len(NCOL(rt)), drop = FALSE])
    dMRRDM(rt, ..., A = 0.4, b = 1.1, t0 = 0.2, v = v, reset = 0.2,
           silent = TRUE)
  },
  lba = function(...) {
    dMRLBA(..., A = 0.4, b = 1.1, t0 = 0.2, mean_v = v4, sd_v = 0.5,
           silent = TRUE)
  },
  lba_reset = function(...) {
    dMRLBA(..., A = 0.4, b = 1.1, t0 = 0.2, mean_v = v4, sd_v = 0.5,
           reset = 0, silent = TRUE)
  }
)

test_that("dMRrace with the accumulators of rtdists is dMRRDM and dMRLBA", {
  skip_if_not_installed("rtdists")
  race <- function(pdf, cdf, ...) {
    dMRrace(rt50, response50, pdf, cdf, A = 0.4, b = 1.1, t0 = 0.2, ...,
            silent = TRUE)
  }
  expect_equal(race(rtdists::dwald, rtdists::pwald, v = v4),
               models$stationary(rt50, response50))
  expect_equal(race(rtdists::dlba_norm, rtdists::plba_norm, mean_v = v4,
                    sd_v = 0.5),
               models$lba(rt50, response50))
  expect_equal(race(rtdists::dlba_norm, rtdists::plba_norm, mean_v = v4,
                    sd_v = 0.5, reset = 0),
               models$lba_reset(rt50, response50))
  # a parameter per selection, with the diffusion of the package
  trial <- race(diffusion_pdf, diffusion_cdf, v = by_selection, reset = 0.2)
  expect_equal(trial, models$changing_reset(rt50, response50))
  # the density of each selection multiplies to that of the trial
  races <- race(diffusion_pdf, diffusion_cdf, v = by_selection, reset = 0.2,
                per_selection = TRUE)
  expect_equal(dim(races), c(50L, 3L))
  expect_equal(apply(races, 1, prod), trial)
  # and st0 changes the first selection only
  rows <- 1:6
  jittered <- function(...) {
    dMRrace(rt50[rows, ], response50[rows, ], diffusion_pdf, diffusion_cdf,
            A = 0.4, b = 1.1, t0 = 0.2, v = by_selection, reset = 0.2,
            st0 = 0.2, silent = TRUE, ...)
  }
  races_st0 <- jittered(per_selection = TRUE)
  expect_equal(apply(races_st0, 1, prod), jittered(), tolerance = 1e-6)
  expect_equal(races_st0[, 2:3], races[rows, 2:3])

  expect_error(race(diffusion_pdf, diffusion_cdf, v = v4,
                    per_selection = TRUE),
               "need reset")
  expect_error(race(diffusion_pdf, diffusion_cdf, v = by_selection),
               "need reset")
  expect_error(race(diffusion_pdf, diffusion_cdf), "named")
})

test_that("a trial can have fewer selections than the others", {
  rt <- rt50
  rt[1:20, 3] <- NA
  rt[1:8, 2] <- NA
  response <- response50
  response[is.na(rt)] <- NA
  made <- rowSums(!is.na(rt))
  for (model in models) {
    alone <- numeric(50)
    for (m in 1:3) {
      rows <- which(made == m)
      alone[rows] <- model(rt[rows, 1:m, drop = FALSE],
                           response[rows, 1:m, drop = FALSE])
    }
    expect_equal(model(rt, response), alone)
  }
  expect_error(models$stationary(cbind(NA, 0.9), cbind(NA, 2)),
               "and so do the selections after it")
  expect_error(models$stationary(cbind(0.5, 0.9), cbind(1, NA)),
               "needs to be NA in rt and in response")
  expect_error(models$stationary(cbind(NA, NA), cbind(NA, NA)),
               "needs a deadline")
})

test_that("a deadline adds that no other accumulator finished by then", {
  skip_if_not_installed("rtdists")
  one <- cbind(0.6, NA)
  none <- cbind(NA, NA)
  first <- cbind(2, NA)
  # closed form
  pars <- list(A = 0.4, b = 1.1, t0 = 0.2)
  wald <- function(f, rt, acc) {
    vapply(acc, function(j) do.call(f, c(list(rt, v = v4[j]), pars)), 0)
  }
  survive <- function(rt, acc) prod(1 - wald(rtdists::pwald, rt, acc))
  expect_equal(models$stationary(none, none, deadline = 1), survive(1, 1:4))
  expect_equal(models$stationary(one, first, deadline = 1),
               wald(rtdists::dwald, 0.6, 2) * survive(1, c(1, 3, 4)))
  # the quadrature gives the same when the drift rates do not change
  same <- lapply(v4, function(x) matrix(x, 1, 2))
  quadrature <- function(...) {
    dMRRDM(..., A = 0.4, b = 1.1, t0 = 0.2, v = same, silent = TRUE)
  }
  expect_equal(quadrature(none, none, deadline = 1),
               models$stationary(none, none, deadline = 1), tolerance = 1e-10)
  expect_equal(quadrature(one, first, deadline = 1),
               models$stationary(one, first, deadline = 1), tolerance = 1e-10)
  # with a reset the wait is a race from the reset value without a winner
  later <- list(A = 0, b = 1.1 - 0.2, t0 = 0)
  waited <- prod(1 - vapply(c(1, 3, 4), function(j) {
    do.call(rtdists::pwald, c(list(0.4, v = v4[j]), later))
  }, 0))
  expect_equal(
    models$reset(one, first, deadline = 1),
    wald(rtdists::dwald, 0.6, 2) * survive(0.6, c(1, 3, 4)) * waited
  )
  # no deadline for a trial with all its selections, or with deadline NA
  both <- rbind(c(0.6, 0.9), c(0.6, NA))
  picked <- rbind(c(2, 1), c(2, NA))
  for (model in models[c("stationary", "changing", "reset", "lba")]) {
    expect_equal(model(both, picked, deadline = c(5, NA)),
                 c(model(both[1, , drop = FALSE], picked[1, , drop = FALSE]),
                   model(0.6, 2)))
  }
  # st0 moves the deadline with the RTs
  u <- (seq_len(2000) - 0.5) / 2000 * 0.3
  expect_equal(models$changing(one, first, deadline = 1, st0 = 0.3),
               mean(models$changing(cbind(0.6 - u, NA), first[rep(1, 2000), ],
                                    deadline = 1 - u)),
               tolerance = 1e-6)
  expect_error(models$stationary(one, first, deadline = 0.5),
               "deadline cannot be before")
  expect_error(models$stationary(one, first, deadline = c(1, 2)),
               "deadline needs to be one value")
})

test_that("stopped trials have the probability that simulation gives them", {
  set.seed(11)
  n <- 2e5
  deadline <- 1
  check <- function(sim, density) {
    stopped <- is.na(sim$rt_2) | sim$rt_2 > deadline
    expect_close(mean(is.na(sim$rt_1) | sim$rt_1 > deadline),
                 density(cbind(NA, NA), cbind(NA, NA)), n)
    one <- function(t) {
      density(cbind(t, NA), cbind(rep(1, length(t)), NA))
    }
    p <- integrate(one, 0.2, 0.7, rel.tol = 1e-5)$value
    expect_close(mean(!is.na(sim$rt_1) & sim$response_1 == 1 &
                        sim$rt_1 <= 0.7 & stopped), p, n)
  }
  check(rMRRDM(n, 2, A = 0.4, b = 1.1, t0 = 0.2, v = v_changing, gamma = 0.5,
               silent = TRUE),
        function(rt, response) {
          dMRRDM(rt, response, A = 0.4, b = 1.1, t0 = 0.2, v = v_changing,
                 gamma = 0.5, deadline = deadline, silent = TRUE)
        })
  check(rMRLBA(n, 2, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3, sd_v = 0.5,
               reset = 0.3, silent = TRUE),
        function(rt, response) {
          dMRLBA(rt, response, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3,
                 sd_v = 0.5, reset = 0.3, deadline = deadline, silent = TRUE)
        })
  # the accumulators compete, and can have a drift rate of 0 or below
  check(rMRLBA(n, 2, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3, sd_v = 0.5,
               gamma = 0.6, args.dist = list(posdrift = FALSE),
               silent = TRUE),
        function(rt, response) {
          dMRLBA(rt, response, A = 0.4, b = 1.1, t0 = 0.2, mean_v = v3,
                 sd_v = 0.5, gamma = 0.6, args.dist = list(posdrift = FALSE),
                 deadline = deadline, silent = TRUE)
        })
})

test_that("a model with an accumulator of its own can be built on dMRrace", {
  # recall: races with drift variability, a cue, typing time and guesses
  d_acc <- function(rt, A, b, t0, v, eta, type) {
    t <- pmax(rt - t0 - type, 0)
    k <- 1 + eta^2 * t
    ifelse(t > 0, b / sqrt(2 * pi * t^3 * k) *
             exp(-(b - v * t)^2 / (2 * t * k)), 0)
  }
  p_acc <- function(rt, A, b, t0, v, eta, type) {
    t <- pmax(rt - t0 - type, 0)
    sk <- sqrt(t * (1 + eta^2 * t))
    ifelse(t > 0, pnorm((v * t - b) / sk) +
             exp(2 * b * v + 2 * (b * eta)^2) *
             pnorm(-((v + 2 * b * eta^2) * t + b) / sk), 0)
  }
  b <- 1.3
  eta <- 0.6
  start <- 0.8
  letters <- rbind(c(5, 7, 4, 6), c(6, 4, 8, 5), c(7, 5, 6, 4)) * 0.15
  base <- rbind(c(0.3, -0.3, 0.3, 0.3), c(-0.3, 0.3, 0.3, -0.3),
                c(0.3, 0.3, -0.3, 0.3))
  rt <- rbind(c(2.1, 3.9, 5.2, 9.5), c(1.9, 4.4, NA, NA), c(3.0, NA, NA, NA))
  response <- rbind(c(2, 3, 1, 4), c(3, 4, NA, NA), c(1, NA, NA, NA))
  made <- rowSums(!is.na(rt))
  cued <- function(trial, race) {
    if (race == 1) {
      return(base[trial, ])
    }
    base[trial, ] + 1.2 * (1:4 == response[trial, race - 1] + 1)
  }
  # drift rates and typing times of each race
  v <- lapply(1:4, function(word) {
    t(vapply(1:3, function(trial) {
      vapply(1:4, function(race) {
        if (race > made[trial] + 1) 0 else cued(trial, race)[word]
      }, 0)
    }, numeric(4)))
  })
  won <- matrix(letters[cbind(rep(1:3, 4), as.vector(response))], 3, 4)
  type <- lapply(1:4, function(word) ifelse(is.na(won), letters[, word], won))
  races <- dMRrace(rt, response, pdf = d_acc, cdf = p_acc, A = 0, b = b,
                   t0 = start, v = v, eta = eta, type = type, reset = 0,
                   deadline = 30, per_selection = TRUE,
                   silent = TRUE)
  recall <- !is.na(response)
  ours <- races
  ours[recall] <- 0.99 * races[recall] + 0.01 / ((5 - col(rt))[recall] * 60)

  # written out race by race
  each_word <- function(f, t, v) {
    vapply(seq_along(v), function(j) f(t[j], 0, b, 0, v[j], eta, 0), 0)
  }
  direct <- matrix(NA_real_, 3, 4)
  for (trial in 1:3) {
    recalled <- response[trial, seq_len(made[trial])]
    times <- c(0, rt[trial, seq_len(made[trial])], 30)
    for (race in seq_len(min(made[trial] + 1, 4))) {
      active <- setdiff(1:4, recalled[seq_len(race - 1)])
      drift <- cued(trial, race)[active]
      waited <- times[race + 1] - times[race] - if (race == 1) start else 0
      direct[trial, race] <- if (race > made[trial]) {
        prod(1 - each_word(p_acc, waited - letters[trial, active], drift))
      } else {
        winner <- active == recalled[race]
        deciding <- rep(waited - letters[trial, recalled[race]],
                        length(active))
        0.99 * each_word(d_acc, deciding, drift)[winner] *
          prod(1 - each_word(p_acc, deciding, drift)[!winner]) +
          0.01 / (length(active) * 60)
      }
    }
  }
  expect_equal(ours, direct)
  expect_true(all(direct[!is.na(direct)] > 0))
})

test_that("arguments that would be read wrongly or give NaN are errors", {
  d <- function(...) {
    dMRRDM(cbind(0.6, 0.9), cbind(1, 2), A = 0, b = 1, t0 = 0.2, ...,
           silent = TRUE)
  }
  # a matrix of drift rates is not one accumulator per element
  expect_error(d(v = matrix(1, 1, 3)), "v cannot be a matrix")
  expect_error(rMRRDM(2, k = 2, A = 0, b = 1, t0 = 0.2, v = matrix(1, 2, 3),
                      silent = TRUE), "v cannot be a matrix")
  expect_error(dMRRDM(cbind(0.6, NA), cbind(1, NA), A = 0, b = 1, t0 = 0.2,
                      v = c(1, 1, 1), deadline = Inf, silent = TRUE),
               "deadline needs to be one value")
  # gamma is checked whatever its values
  expect_error(d(v = c(1, 1, 1), gamma = c(0, 0, 0)), "gamma needs to be")
  expect_error(d(v = c(1, 1, 1), gamma = NA), "gamma needs to be")
  expect_equal(d(v = c(1, 1, 1), gamma = c(0, 0)), d(v = c(1, 1, 1)),
               tolerance = 1e-10)
  # the simulators check st0 and k as the densities do
  r <- function(...) {
    rMRRDM(2, A = 0, b = 1, t0 = 0.2, v = c(1, 1, 1), silent = TRUE, ...)
  }
  expect_error(r(k = 2, st0 = -1), "st0 needs to be")
  expect_error(r(k = 2, gamma = 0.2, st0 = -1), "st0 needs to be")
  expect_error(r(k = 1.5), "k needs to be")
  expect_error(r(k = NA), "k needs to be")
  # scale_v only for the gamma, and not with rate_v
  lba <- function(...) {
    dMRLBA(cbind(0.6, 0.9), cbind(1, 2), A = 0.5, b = 1, t0 = 0.2, ...,
           silent = TRUE)
  }
  expect_error(lba(mean_v = c(1, 1, 1), sd_v = 1, scale_v = 5),
               "unused argument")
  expect_error(lba(shape_v = c(1, 1, 1), rate_v = 3, scale_v = 2,
                   distribution = "gamma"), "cannot both be given")
})
