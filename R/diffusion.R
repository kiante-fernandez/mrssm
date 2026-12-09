# Racing diffusion with drift rates that change between selections.
# Everything is in units of s.

# Base drift rate minus gamma times the best other racing accumulator's.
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

# First passage from x0 to b at time t, for a drift of either sign.
wald_pdf_from <- function(t, x0, b, v) {
  d <- b - x0
  d / sqrt(2 * pi * t^3) * exp(-(d - v * t)^2 / (2 * t))
}

wald_surv_from <- function(t, x0, b, v) {
  d <- b - x0
  lower <- stats::pnorm(-(d + v * t) / sqrt(t), log.p = TRUE)
  stats::pnorm((d - v * t) / sqrt(t)) - exp(2 * v * d + lower)
}

# Position at time t of a diffusion from x0 that has not reached b.
position_density <- function(x, t, x0, b, v) {
  stats::dnorm(x, x0 + v * t, sqrt(t)) -
    exp(2 * v * (b - x0)) * stats::dnorm(x, 2 * b - x0 + v * t, sqrt(t))
}

# The three functions above for a start uniform in [0, A]: their average
# over x0. As in rtdists, A / 2 < 1e-10 is a start at 0.
no_interval <- function(A, n = length(A)) {
  rep_len(A, n) < 2e-10
}

wald_pdf_start <- function(t, A, b, v) {
  at_zero <- wald_pdf_from(t, 0, b, v)
  if (all(no_interval(A))) {
    return(at_zero)
  }
  z <- function(d) (d - v * t) / sqrt(t)
  out <- v * (stats::pnorm(z(b)) - stats::pnorm(z(b - A))) +
    (stats::dnorm(z(b - A)) - stats::dnorm(z(b))) / sqrt(t)
  ifelse(no_interval(A, length(out)), at_zero, pmax(out / A, 0))
}

# Averaged numerically: the closed form divides by v and loses its digits
# for a drift rate near 0.
wald_surv_start <- function(t, A, b, v) {
  if (all(no_interval(A))) {
    return(wald_surv_from(t, 0, b, v))
  }
  n <- max(length(t), length(A), length(b), length(v))
  q <- legendre(START_NODES)
  drop(wald_surv_from(t, outer(rep_len(A, n), q$nodes), b, v) %*% q$weights)
}

position_start <- function(x, t, A, b, v) {
  at_zero <- position_density(x, t, 0, b, v)
  if (all(no_interval(A))) {
    return(at_zero)
  }
  p <- function(q, log.p = FALSE) stats::pnorm(q / sqrt(t), log.p = log.p)
  # in logs: exp(2 v (x - b)) is large for a negative drift far below b
  upper <- p(x - 2 * b + v * t + A, log.p = TRUE)
  lower <- p(x - 2 * b + v * t, log.p = TRUE)
  image <- exp(2 * v * (x - b) + upper + log1p(-exp(lower - upper)))
  out <- (p(x - v * t) - p(x - A - v * t) - image) / A
  ifelse(no_interval(A, length(out)), at_zero, out)
}

# The diffusion in the form the race level takes an accumulator.
diffusion_pdf <- function(rt, A, b, t0, v) {
  t <- rt - t0
  ifelse(t > 0, wald_pdf_start(pmax(t, 0), A, b, v), 0)
}

diffusion_cdf <- function(rt, A, b, t0, v) {
  t <- rt - t0
  ifelse(t > 0, 1 - wald_surv_start(pmax(t, 0), A, b, v), 0)
}

# The grid of evidence values follows each accumulator. After a selection of
# duration t with drift rate v, evidence that was in [lo, hi] is in
# [min(lo + v t, b) - REACH sqrt(t), min(b, hi + v t + REACH sqrt(t))], up to
# a normal tail beyond REACH standard deviations. The number of nodes is
# PER_SD for each standard deviation of the narrower of the two kernels the
# grid meets: the one that carries evidence onto it and the one that carries
# it on.
# ponytail: at most QUAD_NODES[2] nodes, which stops resolving the kernel
# when two selections are less than about 1 ms apart; raise it (the cost
# grows with its square) if such trials matter
QUAD_REACH <- 8
QUAD_PER_SD <- 3
QUAD_NODES <- c(20, 400)
START_NODES <- 100

# Gauss-Legendre nodes and weights on [0, 1], kept for each number asked for.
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

# Density of one trial; drift is selections x accumulators. A response of NA
# is a time in which no accumulator finished (the end of a censored trial).
diffusion_trial <- function(gap, response, drift, A, b) {
  k <- length(gap)
  racing <- rep(TRUE, length(b))
  # where the evidence of each racing accumulator is: an interval, and on it
  # the nodes x with the probability at each, given it has not finished
  lo <- numeric(length(b))
  hi <- A
  at <- vector("list", length(b))
  out <- 1
  for (i in seq_len(k)) {
    t <- gap[i]
    v <- drift[i, ]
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
      if (!is.finite(out) || out <= 0) {
        return(max(out, 0))
      }
      if (i == k) {
        next
      }
      lo[j] <- min(lo[j] + v[j] * t, b[j]) - QUAD_REACH * sqrt(t)
      hi[j] <- min(b[j], hi[j] + v[j] * t + QUAD_REACH * sqrt(t))
      width <- hi[j] - lo[j]
      n <- ceiling(QUAD_PER_SD * width / sqrt(min(t, gap[i + 1])))
      q <- legendre(min(max(n, QUAD_NODES[1]), QUAD_NODES[2]))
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

# Parameters in units of s. drift(i, racing, response, rt) gives the drift
# rates of selection i from the selections made before it.
changing_pars <- function(A, b, t0, v, s, gamma, drift_fun, reset, nn, k,
                          silent) {
  check_t0(t0)
  if (!is.list(v)) {
    v <- as.list(v)
  }
  n_v <- length(v)
  if (!silent) {
    message("Results based on ", n_v, " accumulators/drift rates.")
  }
  pars <- Map(par_matrix, list(A = A, b = b, t0 = t0, s = s),
              c("A", "b", "t0", "s"), FALSE,
              MoreArgs = list(nn = nn, n_v = n_v))
  if (any(pars$b < pars$A)) {
    stop("b cannot be smaller than A!", call. = FALSE)
  }
  if (!is.numeric(gamma) || !length(gamma) %in% c(1, k)) {
    stop("gamma needs to be one value, or one value per selection.",
         call. = FALSE)
  }
  if (!is.null(reset)) {
    reset <- reset_matrix(reset, pars) / pars$s
  }
  base <- selection_array(v, "v", nn, k)
  gamma <- rep(gamma, length.out = k)
  drift <- function(i, racing, response, rt) {
    out <- matrix(base[, , i], nn)
    if (!is.null(drift_fun)) {
      out <- drift_fun(out, i, racing, response, rt)
      if (!is.numeric(out) || !identical(dim(out), dim(racing))) {
        stop("drift_fun needs to return a numeric matrix with one row per ",
             "trial and one column per accumulator.", call. = FALSE)
      }
    }
    compete(out, racing, gamma[i]) / pars$s
  }
  list(A = pars$A / pars$s, b = pars$b / pars$s, t0 = pars$t0[, 1],
       n_v = n_v, reset = reset, drift = drift)
}

# x with the selections from i on removed.
before <- function(x, i) {
  x[, seq_len(ncol(x)) >= i] <- NA
  x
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

  # drift rates of each selection, given the selections observed before it
  racing <- matrix(TRUE, nn, n_v)
  drift <- array(dim = c(nn, n_v, k))
  for (j in seq_len(k)) {
    drift[, , j] <- pars$drift(j, racing, before(response, j), before(rt, j))
    made <- which(!is.na(response[, j]))
    racing[cbind(made, response[made, j])] <- FALSE
  }
  time <- cbind(rt, data$end)
  if (!is.null(reset)) {
    races <- reset_density(
      data,
      list(A = pars$A, b = pars$b, t0 = matrix(pars$t0, nn, n_v),
           v = drift),
      pars$reset, diffusion_pdf, diffusion_cdf
    )
    return(with_st0(function(rt, i) apply(races(rt, i), 1, prod), time, st0))
  }

  density <- function(rt, i) {
    time <- rt - pars$t0[i]
    vapply(seq_along(i), function(row) {
      trial <- i[row]
      made <- seq_len(data$made[trial])
      steps <- c(made, if (data$censored[trial]) k + 1)
      gap <- diff(c(0, time[row, steps]))
      if (gap[1] <= 0) {
        # before the accumulators start: no selection can be made
        return(as.numeric(length(made) == 0))
      }
      diffusion_trial(gap, response[trial, seq_along(steps)],
                      t(matrix(drift[trial, , seq_along(steps)], n_v)),
                      pars$A[trial, ], pars$b[trial, ])
    }, 0)
  }
  tied <- rowSums(rt[, -1, drop = FALSE] <= rt[, -k, drop = FALSE],
                  na.rm = TRUE) > 0
  out <- rep(NA_real_, nn)
  ok <- which(!tied)
  out[ok] <- with_st0(function(rt, i) density(rt, ok[i]),
                      time[ok, , drop = FALSE], rep(st0, length.out = nn)[ok])
  if (any(tied)) {
    warning("NA returned for trials with two selections at the same RT: ",
            "they have no density if the drift rates change between ",
            "selections.", call. = FALSE)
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
  nondecision <- pars$t0 + stats::runif(n, 0, rep(st0, length.out = n))
  x <- matrix(stats::runif(n * n_v, 0, pars$A), n, n_v)
  drift <- NULL
  draw <- function(i, racing, response, rt) {
    drift <<- pars$drift(i, racing, response, rt + nondecision)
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
  race_frame(sim$rt + nondecision, sim$response, 0)
}
