# Racing diffusion with drift rates that change between selections.
# Everything is in units of s.

# Base drift rate minus gamma times the best other racing accumulator's.
compete <- function(base, racing, gamma) {
  if (is_ad(base) || is_ad(gamma)) {
    return(base - gamma * best_other_ad(base, racing))
  }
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

# The best other racing accumulator's under AD, where pmax() cannot be used.
best_other_ad <- function(base, racing) {
  best <- base * 0
  for (row in seq_len(nrow(base))) {
    for (i in seq_len(ncol(base))) {
      others <- racing[row, ] & seq_len(ncol(base)) != i
      if (any(others)) {
        best[row, i] <- max(base[row, others])
      }
    }
  }
  best
}

# First passage from x0 to b at time t, for a drift of either sign.
wald_pdf_from <- function(t, x0, b, v) {
  d <- b - x0
  d / sqrt(2 * pi * t^3) * exp(-(d - v * t)^2 / (2 * t))
}

wald_surv_from <- function(t, x0, b, v) {
  d <- b - x0
  lower <- pnorm(-(d + v * t) / sqrt(t), log.p = TRUE)
  pnorm((d - v * t) / sqrt(t)) - exp(2 * v * d + lower)
}

# Time to go a distance d at drift v: a negative drift gets there with
# probability exp(2 v d), and otherwise never.
r_passage <- function(d, v) {
  out <- statmod::rinvgauss(length(d), mean = d / abs(v), shape = d^2)
  away <- which(v < 0)
  out[away[stats::runif(length(away)) > exp(2 * v[away] * d[away])]] <- Inf
  out
}

# Position at time t of a diffusion from x0 that has not reached b.
position_density <- function(x, t, x0, b, v) {
  (exp(-(x - x0 - v * t)^2 / (2 * t)) -
     exp(2 * v * (b - x0) - (x - 2 * b + x0 - v * t)^2 / (2 * t))) /
    sqrt(2 * pi * t)
}

# The three functions above for a start uniform in [0, A]. As in rtdists,
# A / 2 < 1e-10 is a start at 0.
no_interval <- function(A, n = length(A)) {
  rep_len(value_of(A), n) < 2e-10
}

wald_pdf_start <- function(t, A, b, v) {
  at_zero <- wald_pdf_from(t, 0, b, v)
  if (all(no_interval(A))) {
    return(at_zero)
  }
  z <- function(d) (d - v * t) / sqrt(t)
  out <- (v * (pnorm(z(b)) - pnorm(z(b - A))) +
            (dnorm(z(b - A)) - dnorm(z(b))) / sqrt(t)) / A
  flat <- no_interval(A, length(out))
  at_zero <- rep(at_zero, length.out = length(out))
  if (is_ad(out)) {
    return(put(out, at_zero[flat], flat))
  }
  ifelse(flat, at_zero, pmax(out, 0))
}

# In closed form, but numerically under AD, where v A is near 0 (the closed
# form cancels) and where the closed form is not finite (an NA or infinite
# drift rate).
wald_surv_start <- function(t, A, b, v) {
  if (all(no_interval(A))) {
    return(wald_surv_from(t, 0, b, v))
  }
  if (any_ad(t, A, b, v)) {
    return(surv_average(t, A, b, v))
  }
  n <- max(length(t), length(A), length(b), length(v))
  t <- rep_len(t, n)
  A <- rep_len(A, n)
  b <- rep_len(b, n)
  v <- rep_len(v, n)
  st <- sqrt(t)
  # integrals over the distance d to b of the two terms of wald_surv_from()
  ramp <- function(d) {
    z <- (d - v * t) / st
    st * (z * pnorm(z) + dnorm(z))
  }
  image <- function(d) {
    exp(2 * v * d + pnorm(-(d + v * t) / st, log.p = TRUE)) +
      pnorm((d - v * t) / st)
  }
  out <- (ramp(b) - ramp(b - A) - (image(b) - image(b - A)) / (2 * v)) / A
  todo <- which(!is.finite(out) | abs(v * A) < 1e-3)
  out[todo] <- surv_average(t[todo], A[todo], b[todo], v[todo])
  out
}

surv_average <- function(t, A, b, v) {
  n <- max(length(t), length(A), length(b), length(v))
  q <- legendre(START_NODES)
  drop(wald_surv_from(t, outer(rep_len(A, n), q$nodes), b, v) %*% q$weights)
}

position_start <- function(x, t, A, b, v) {
  at_zero <- position_density(x, t, 0, b, v)
  if (all(no_interval(A))) {
    return(at_zero)
  }
  p <- function(q, log.p = FALSE) pnorm(q / sqrt(t), log.p = log.p)
  # in logs: exp(2 v (x - b)) is large for a negative drift far below b
  upper <- p(x - 2 * b + v * t + A, log.p = TRUE)
  lower <- p(x - 2 * b + v * t, log.p = TRUE)
  image <- exp(2 * v * (x - b) + upper + log1p(-exp(lower - upper)))
  out <- (p(x - v * t) - p(x - A - v * t) - image) / A
  flat <- no_interval(A, length(out))
  at_zero <- rep(at_zero, length.out = length(out))
  if (is_ad(out)) {
    return(put(out, at_zero[flat], flat))
  }
  ifelse(flat, at_zero, out)
}

# The diffusion as an accumulator: 0 until the non-decision time has passed.
diffusion_pdf <- function(rt, A, b, t0, v) {
  t <- rt - t0
  started <- value_of(t) > 0
  t[!started] <- 1
  wald_pdf_start(t, A, b, v) * started
}

diffusion_cdf <- function(rt, A, b, t0, v) {
  t <- rt - t0
  started <- value_of(t) > 0
  t[!started] <- 1
  (1 - wald_surv_start(t, A, b, v)) * started
}

# An accumulator function of the diffusion with the arguments of dwald.
with_s <- function(f) {
  function(rt, A, b, t0, v, s) {
    if (any(value_of(b) < value_of(A))) {
      stop("b cannot be smaller than A!", call. = FALSE)
    }
    f(rt, A / s, b / s, t0, v / s)
  }
}

# The quadrature grid follows each accumulator: after a selection of duration
# t, evidence in [lo, hi] is within REACH sd of [lo + v t, hi + v t], below b.
# PER_SD nodes per sd of the narrower kernel, within NODES; the upper limit
# stops resolving selections less than about 1 ms apart.
QUAD_REACH <- 8
QUAD_PER_SD <- 3
QUAD_NODES <- c(20, 400)
START_NODES <- 100

# Gauss-Legendre nodes and weights on [0, 1], kept for each n.
quad_rules <- new.env(parent = emptyenv())
legendre <- function(n) {
  key <- as.character(n)
  if (is.null(quad_rules[[key]])) {
    q <- statmod::gauss.quad(n, kind = "legendre")
    quad_rules[[key]] <- list(nodes = (q$nodes + 1) / 2,
                              weights = q$weights / 2)
  }
  quad_rules[[key]]
}

# position_density() for each pair of an end x and a start x0.
position_kernel <- function(x, t, x0, b, v) {
  end <- x - v * t
  image <- rep(2 * v * (b - x0), each = length(x))
  (exp(-outer(end, x0, "-")^2 / (2 * t)) -
     exp(image - outer(end - 2 * b, x0, "+")^2 / (2 * t))) / sqrt(2 * pi * t)
}

# Density of one trial; drift has the drift rates of each selection. A
# response of NA is a time in which no accumulator finished.
diffusion_trial <- function(gap, response, drift, A, b) {
  k <- length(gap)
  racing <- rep(TRUE, length(b))
  # evidence of each racing accumulator: an interval, nodes x and weights p
  lo <- numeric(length(b))
  hi <- A
  at <- vector("list", length(b))
  out <- 1
  for (i in seq_len(k)) {
    t <- gap[i]
    v <- drift[[i]]
    acc <- response[i]
    if (!is.na(acc)) {
      out <- out * if (i == 1) {
        wald_pdf_start(t, A[acc], b[acc], v[acc])
      } else {
        sum(at[[acc]]$p * wald_pdf_from(t, at[[acc]]$x, b[acc], v[acc]))
      }
      racing[acc] <- FALSE
    }
    for (j in which(racing)) {
      from <- at[[j]]
      surv <- if (i == 1) {
        wald_surv_start(t, A[j], b[j], v[j])
      } else {
        sum(from$p * wald_surv_from(t, from$x, b[j], v[j]))
      }
      out <- out * surv
      if (!is.finite(value_of(out)) || value_of(out) <= 0) {
        return(max(out, 0))
      }
      if (i == k) {
        next
      }
      lo <- put(lo, lower_of(lo[j] + v[j] * t, b[j]) - QUAD_REACH * sqrt(t),
                j)
      hi <- put(hi, lower_of(b[j], hi[j] + v[j] * t + QUAD_REACH * sqrt(t)),
                j)
      width <- hi[j] - lo[j]
      n <- ceiling(value_of(QUAD_PER_SD * width / sqrt(min(t, gap[i + 1]))))
      q <- legendre(min(max(n, QUAD_NODES[1], na.rm = TRUE), QUAD_NODES[2]))
      x <- lo[j] + width * q$nodes
      moved <- if (i == 1) {
        position_start(x, t, A[j], b[j], v[j])
      } else {
        as.vector(position_kernel(x, t, from$x, b[j], v[j]) %*% from$p)
      }
      at[[j]] <- list(x = x, p = width * q$weights * moved / surv)
    }
  }
  out
}

changing_pars <- function(A, b, t0, v, s, gamma, drift_fun, reset, nn, k,
                          silent) {
  pars <- race_pars(list(A = A, b = b, t0 = t0, s = s, v = v), "v", nn,
                    silent, k)
  if (any(value_of(pars$b) < value_of(pars$A))) {
    stop("b cannot be smaller than A!", call. = FALSE)
  }
  if (!is.numeric(gamma) || !length(gamma) %in% c(1, k)) {
    stop("gamma needs to be one value, or one value per selection.",
         call. = FALSE)
  }
  if (!is.null(reset)) {
    reset <- reset_matrix(reset, pars) / pars$s
  }
  gamma <- rep(gamma, length.out = k)
  drift <- function(i, racing, response, rt) {
    out <- if (is.matrix(pars$v)) pars$v else pars$v[[i]]
    if (!is.null(drift_fun)) {
      out <- drift_fun(out, i, racing, response, rt)
      if (!is.numeric(out) || !identical(dim(out), dim(racing))) {
        stop("drift_fun needs to return a numeric matrix with one row per ",
             "trial and one column per accumulator.", call. = FALSE)
      }
    }
    compete(out, racing, gamma[i]) / pars$s
  }
  list(A = pars$A / pars$s, b = pars$b / pars$s, t0 = pars$t0,
       n_v = ncol(pars$b), reset = reset, drift = drift)
}

diffusion_race <- function(rt, response, A, b, t0, v, s, st0, gamma,
                           drift_fun, reset, deadline, silent) {
  data <- trials(rt, response, deadline)
  rt <- data$rt
  response <- data$response
  nn <- nrow(rt)
  k <- ncol(rt)
  pars <- changing_pars(A, b, t0, v, s, gamma, drift_fun, reset, nn, k,
                        silent)
  n_v <- pars$n_v
  selected(response, n_v)

  racing <- matrix(TRUE, nn, n_v)
  drift <- vector("list", k)
  for (j in seq_len(k)) {
    later <- col(rt) >= j
    drift[[j]] <- pars$drift(j, racing, replace(response, later, NA),
                             replace(rt, later, NA))
    made <- which(!is.na(response[, j]))
    racing[cbind(made, response[made, j])] <- FALSE
  }
  time <- cbind(rt, data$end)
  ad <- any_ad(pars, drift, st0)
  if (!is.null(reset)) {
    races <- reset_density(
      data, list(A = pars$A, b = pars$b, t0 = pars$t0, v = drift),
      pars$reset, diffusion_pdf, diffusion_cdf
    )
    return(with_st0(function(rt, i) row_prod(races(rt, i)), time, st0,
                    pars$t0[, 1]))
  }

  # under AD the recursion in R, which RTMB records; else the same in C++
  density <- function(rt, i) {
    if (!ad) {
      return(diffusion_trials(
        rt - pars$t0[i, 1], response[i, , drop = FALSE], data$made[i],
        data$censored[i], unlist(lapply(drift, function(x) x[i, ])),
        pars$A[i, , drop = FALSE], pars$b[i, , drop = FALSE], QUAD_REACH,
        QUAD_PER_SD, QUAD_NODES, START_NODES, legendre
      ))
    }
    combine(lapply(seq_along(i), function(row) {
      trial <- i[row]
      made <- seq_len(data$made[trial])
      steps <- c(made, if (data$censored[trial]) k + 1)
      until <- rt[row, steps] - pars$t0[trial, 1]
      gap <- until
      gap[-1] <- until[-1] - until[-length(until)]
      if (value_of(gap[1]) <= 0) {
        # before the accumulators start: no selection can be made
        return(as.numeric(length(made) == 0))
      }
      diffusion_trial(gap, response[trial, seq_along(steps)],
                      lapply(drift[seq_along(steps)], function(x) x[trial, ]),
                      pars$A[trial, ], pars$b[trial, ])
    }))
  }
  tied <- rowSums(rt[, -1, drop = FALSE] <= rt[, -k, drop = FALSE],
                  na.rm = TRUE) > 0
  ok <- which(!tied)
  out <- with_st0(function(rt, i) density(rt, ok[i]),
                  time[ok, , drop = FALSE], rep(st0, length.out = nn)[ok],
                  pars$t0[ok, 1])
  if (any(tied)) {
    warning("NA returned for trials with two selections at the same RT: ",
            "they have no density if the drift rates change between ",
            "selections.", call. = FALSE)
    out <- put(rep(NA_real_, nn), out, ok)
  }
  out
}

# Position of a free diffusion, kept with the chance its path stayed below b.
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

# Exact: finishing times are drawn from where each accumulator is.
r_diffusion_race <- function(n, k, A, b, t0, v, s, st0, gamma, drift_fun,
                             reset, silent) {
  check_k(k, length(v))
  pars <- changing_pars(A, b, t0, v, s, gamma, drift_fun, reset, n, k, silent)
  n_v <- pars$n_v
  # drawn before the race: drift_fun is given the RTs, which include it
  check_st0(st0)
  nondecision <- pars$t0[, 1] + stats::runif(n, 0, rep(st0, length.out = n))
  x <- matrix(stats::runif(n * n_v, 0, pars$A), n, n_v)
  drift <- NULL
  draw <- function(i, racing, response, rt) {
    drift <<- pars$drift(i, racing, response, rt + nondecision)
    matrix(r_passage(pars$b - x, drift), n, n_v)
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
  race_frame(sim$rt + nondecision, sim$response, 0)
}
