# The racing diffusion model when the drift rates change from one selection
# to the next: v has a drift rate per selection, or the racing accumulators
# compete (gamma is not 0). Each accumulator that is still racing carries its
# position into the next selection, so the density of a trial needs the
# distribution of that position. The accumulators start at 0, and positions,
# thresholds and drift rates are in units of the diffusion constant s.

# Base drift rates as a trials x accumulators x selections array. v is a
# vector with one drift rate per accumulator, or a list with one element per
# accumulator: a vector of trialwise drift rates, or a matrix with one row
# per trial and one column per selection.
drift_array <- function(v, nn, k) {
  if (!is.list(v)) {
    v <- as.list(v)
  }
  out <- array(dim = c(nn, length(v), k))
  for (i in seq_along(v)) {
    x <- v[[i]]
    if (!is.numeric(x) || length(x) < 1) {
      stop("v[[", i, "]] needs to be a numeric vector or matrix!",
           call. = FALSE)
    }
    if (is.matrix(x)) {
      if (!nrow(x) %in% c(1, nn) || !ncol(x) %in% c(1, k)) {
        stop("if v[[", i, "]] is a matrix, it needs one row per trial and ",
             "one column per selection.", call. = FALSE)
      }
      x <- x[rep_len(seq_len(nrow(x)), nn), rep_len(seq_len(ncol(x)), k)]
    }
    out[, i, ] <- matrix(rep(x, length.out = nn * k), nn, k)
  }
  out
}

# Drift rates of one selection (trials x accumulators): the base drift rate of
# each racing accumulator minus gamma times the highest base drift rate among
# the other racing accumulators. An accumulator without a competitor keeps
# its base drift rate.
compete <- function(base, racing, gamma) {
  if (gamma == 0) {
    return(base)
  }
  in_race <- base
  in_race[!racing] <- -Inf
  best_other <- vapply(seq_len(ncol(base)), function(i) {
    do.call(pmax, c(list(-Inf), asplit(in_race[, -i, drop = FALSE], 2)))
  }, numeric(nrow(base)))
  best_other <- matrix(best_other, nrow(base), ncol(base))
  best_other[!is.finite(best_other)] <- 0
  base - gamma * best_other
}

# gamma for each selection, from one value or one value per selection.
gamma_per_selection <- function(gamma, k) {
  if (!is.numeric(gamma) || !length(gamma) %in% c(1, k)) {
    stop("gamma needs to be one value, or one value per selection.",
         call. = FALSE)
  }
  rep(gamma, length.out = k)
}

# First-passage density and survival at time t of a diffusion with drift v
# that starts at x0 and is absorbed at b. They hold for a drift of either
# sign.
wald_pdf_from <- function(t, x0, b, v) {
  d <- b - x0
  d / sqrt(2 * pi * t^3) * exp(-(d - v * t)^2 / (2 * t))
}

wald_surv_from <- function(t, x0, b, v) {
  d <- b - x0
  lower <- stats::pnorm(-(d + v * t) / sqrt(t), log.p = TRUE)
  stats::pnorm((d - v * t) / sqrt(t)) - exp(2 * v * d + lower)
}

# Density of the position x at time t of a diffusion with drift v that
# started at x0 and has not reached b (method of images). It integrates to
# the survival probability.
position_density <- function(x, t, x0, b, v) {
  stats::dnorm(x, x0 + v * t, sqrt(t)) -
    exp(2 * v * (b - x0)) * stats::dnorm(x, 2 * b - x0 + v * t, sqrt(t))
}

# Positions are integrated by Gauss-Legendre quadrature from QUAD_LOWER (in
# units of s) to just below the threshold.
# ponytail: fixed order and lower limit, as in the choose_k analysis code;
# make them arguments if a fit needs more accuracy (very short times between
# selections, thresholds far above 10)
QUAD_ORDER <- 100
QUAD_LOWER <- -10

# Density of one trial.
#   gap:      time of each selection since the one before (length k)
#   response: accumulator selected at each time
#   drift:    drift rates, selections x accumulators
#   b:        threshold of each accumulator
#   quad:     nodes and weights of the quadrature on [-1, 1]
diffusion_trial <- function(gap, response, drift, b, quad) {
  k <- length(gap)
  half <- (b - 1e-6 - QUAD_LOWER) / 2
  nodes <- outer(quad$nodes, half) + rep(half + QUAD_LOWER, each = QUAD_ORDER)
  weights <- outer(quad$weights, half)

  racing <- rep(TRUE, length(b))
  # density of the position of each racing accumulator, at its nodes, given
  # that it has not finished (from the second selection on)
  position <- vector("list", length(b))
  out <- 1
  for (i in seq_len(k)) {
    t <- gap[i]
    v <- drift[i, ]
    acc <- response[i]
    out <- out * if (i == 1) {
      wald_pdf_from(t, 0, b[acc], v[acc])
    } else {
      sum(weights[, acc] * position[[acc]] *
            wald_pdf_from(t, nodes[, acc], b[acc], v[acc]))
    }
    racing[acc] <- FALSE
    for (j in which(racing)) {
      x <- nodes[, j]
      if (i == 1) {
        surv <- wald_surv_from(t, 0, b[j], v[j])
        moved <- position_density(x, t, 0, b[j], v[j])
      } else {
        from <- weights[, j] * position[[j]]
        surv <- sum(from * wald_surv_from(t, x, b[j], v[j]))
        if (i < k) {
          kernel <- outer(x, x, function(x, x0) {
            position_density(x, t, x0, b[j], v[j])
          })
          moved <- as.vector(kernel %*% from)
        }
      }
      out <- out * surv
      if (!is.finite(out) || out <= 0) {
        return(max(out, 0))
      }
      if (i < k) {
        position[[j]] <- moved / surv
      }
    }
  }
  out
}

# The parameters for nn trials of k selections: thresholds and reset values
# in units of s (trials x accumulators), t0 (one per trial), base drift rates
# in units of s (trials x accumulators x selections) and gamma (one per
# selection). A is restricted, see dMRRDM().
changing_pars <- function(A, b, t0, v, s, gamma, reset, nn, k, silent) {
  check_t0(t0)
  n_v <- length(v)
  if (!silent) {
    message("Results based on ", n_v, " accumulators/drift rates.")
  }
  pars <- Map(par_matrix, list(A = A, b = b, t0 = t0, s = s),
              c("A", "b", "t0", "s"), FALSE,
              MoreArgs = list(nn = nn, n_v = n_v))
  if (any(pars$A != 0)) {
    stop("A needs to be 0 if the drift rates change between selections.",
         call. = FALSE)
  }
  if (!is.null(reset)) {
    reset <- reset_matrix(reset, pars) / pars$s
  }
  list(b = pars$b / pars$s, t0 = pars$t0[, 1], n_v = n_v, reset = reset,
       v = drift_array(v, nn, k) / as.vector(pars$s),
       gamma = gamma_per_selection(gamma, k))
}

# Density of each trial.
diffusion_race <- function(rt, response, A, b, t0, v, s, st0, gamma, reset,
                           silent) {
  data <- trials(rt, response)
  rt <- data$rt
  response <- data$response
  nn <- nrow(rt)
  k <- ncol(rt)
  pars <- changing_pars(A, b, t0, v, s, gamma, reset, nn, k, silent)
  n_v <- pars$n_v
  selected(response, n_v)

  # drift rates of each selection, given the accumulators still racing
  racing <- matrix(TRUE, nn, n_v)
  drift <- pars$v
  for (j in seq_len(k)) {
    drift[, , j] <- compete(matrix(pars$v[, , j], nn), racing, pars$gamma[j])
    racing[cbind(seq_len(nn), response[, j])] <- FALSE
  }
  # time of each selection since the one before, for the trials in rows i
  gaps <- function(rt, i) {
    time <- rt - pars$t0[i]
    time - cbind(0, time[, -k, drop = FALSE])
  }

  if (!is.null(reset)) {
    # each selection is a new race from the reset values: a closed form
    density <- function(rt, i) {
      gap <- gaps(rt, i)
      zero <- rowSums(gap <= 0, na.rm = TRUE) > 0
      gap[zero, ] <- NA
      row <- seq_along(i)
      on <- matrix(TRUE, length(i), n_v)
      out <- 1
      for (j in seq_len(k)) {
        start <- if (j == 1) 0 * pars$b[i, , drop = FALSE] else pars$reset[i, ]
        start <- matrix(start, length(i), n_v)
        v <- matrix(drift[i, , j], length(i), n_v)
        acc <- cbind(row, response[i, j])
        out <- out * wald_pdf_from(gap[, j], start[acc], pars$b[i, ][acc],
                                   v[acc])
        on[acc] <- FALSE
        surv <- wald_surv_from(gap[, j], start, pars$b[i, , drop = FALSE], v)
        surv[!on] <- 1
        for (col in seq_len(n_v)) {
          out <- out * surv[, col]
        }
      }
      out[zero] <- 0
      out
    }
    return(with_st0(density, rt, st0))
  }

  quad <- statmod::gauss.quad(QUAD_ORDER, kind = "legendre")
  density <- function(rt, i) {
    gap <- gaps(rt, i)
    vapply(seq_along(i), function(row) {
      if (gap[row, 1] <= 0) {
        return(0)
      }
      diffusion_trial(gap[row, ], response[i[row], ],
                      t(matrix(drift[i[row], , ], n_v, k)),
                      pars$b[i[row], ], quad)
    }, 0)
  }
  tied <- rowSums(rt[, -1, drop = FALSE] <= rt[, -k, drop = FALSE]) > 0
  out <- rep(NA_real_, nn)
  ok <- which(!tied & !is.na(rt[, 1]))
  out[ok] <- with_st0(function(rt, i) density(rt, ok[i]),
                      rt[ok, , drop = FALSE], rep(st0, length.out = nn)[ok])
  if (any(tied, na.rm = TRUE)) {
    warning("NA returned for trials with two selections at the same RT: ",
            "they have no density if the drift rates change between ",
            "selections.", call. = FALSE)
  }
  out
}

# Positions at time t of diffusions with drift v that started at x0 and have
# stayed below b: draw the position of a free diffusion and keep it with the
# probability that the path to it stayed below b.
r_position <- function(t, x0, b, v) {
  out <- numeric(length(x0))
  todo <- seq_along(x0)
  while (length(todo) > 0) {
    x <- stats::rnorm(length(todo), x0[todo] + v[todo] * t[todo],
                      sqrt(t[todo]))
    stayed <- 1 - exp(-2 * (b[todo] - x0[todo]) * (b[todo] - x) / t[todo])
    keep <- stats::runif(length(todo)) < stayed
    out[todo[keep]] <- x[keep]
    todo <- todo[!keep]
  }
  out
}

# Random trials. Each selection is exact: the racing accumulators draw their
# finishing times from where they are, the first one is selected, and the
# others are reset, or draw the position they have reached without finishing.
r_diffusion_race <- function(n, k, A, b, t0, v, s, st0, gamma, reset,
                             silent) {
  check_k(k, length(v))
  pars <- changing_pars(A, b, t0, v, s, gamma, reset, n, k, silent)
  n_v <- pars$n_v
  x <- matrix(0, n, n_v)
  drift <- NULL
  draw <- function(i, racing) {
    drift <<- compete(matrix(pars$v[, , i], n), racing, pars$gamma[i])
    d <- pars$b - x
    finish <- statmod::rinvgauss(n * n_v, mean = d / abs(drift), shape = d^2)
    # a negative drift rate reaches the threshold with probability exp(2vd)
    finish[stats::runif(n * n_v) > exp(2 * drift * d)] <- Inf
    matrix(finish, n, n_v)
  }
  after <- function(i, racing, gap) {
    move <- which(racing, arr.ind = TRUE)
    x[move] <<- if (is.null(pars$reset)) {
      r_position(gap[move[, 1]], x[move], pars$b[move], drift[move])
    } else {
      pars$reset[move]
    }
  }
  sim <- select_k(n, k, n_v, draw, after)
  race_frame(sim$rt + pars$t0, sim$response, st0)
}
