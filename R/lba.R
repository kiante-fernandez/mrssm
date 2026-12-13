# The finishing time of one linear ballistic accumulator, for any
# distribution of the drift rate d. With G its distribution function and
# M(v) = E[d; d <= v] its partial mean, an accumulator that starts uniformly
# in [0, A] finishes at t with density
#   f(t) = (M(b / t) - M((b - A) / t)) / A
# and has not finished by t with probability
#   S(t) = (b G(b / t) - (b - A) G((b - A) / t)
#           - t (M(b / t) - M((b - A) / t))) / A.
# Only a positive drift rate finishes. These are the functions of rtdists
# (dlba_norm() and the others), written without the ratio that is 0 / 0
# there at long times.
# ponytail: the lower tail only, so a density below about 1e-16 is not
# resolved (as in rtdists); use the upper tails if fits need earlier RTs.

# cdf, partial mean and density of each drift rate distribution, as
# functions of v >= 0 and its two parameters.
LBA_DRIFT <- list(
  norm = list(
    cdf = function(v, mean_v, sd_v) stats::pnorm(v, mean_v, sd_v),
    part = function(v, mean_v, sd_v) {
      z <- (v - mean_v) / sd_v
      mean_v * stats::pnorm(z) - sd_v * stats::dnorm(z)
    },
    density = function(v, mean_v, sd_v) stats::dnorm(v, mean_v, sd_v)
  ),
  gamma = list(
    cdf = function(v, shape_v, rate_v) stats::pgamma(v, shape_v, rate_v),
    part = function(v, shape_v, rate_v) {
      shape_v / rate_v * stats::pgamma(v, shape_v + 1, rate_v)
    },
    density = function(v, shape_v, rate_v) stats::dgamma(v, shape_v, rate_v)
  ),
  frechet = list(
    cdf = function(v, shape_v, scale_v) exp(-(v / scale_v)^(-shape_v)),
    part = function(v, shape_v, scale_v) {
      scale_v * upper_gamma(1 - 1 / shape_v, (v / scale_v)^(-shape_v))
    },
    density = function(v, shape_v, scale_v) {
      x <- (v / scale_v)^(-shape_v)
      shape_v / v * x * exp(-x)
    }
  ),
  lnorm = list(
    cdf = function(v, meanlog_v, sdlog_v) stats::plnorm(v, meanlog_v, sdlog_v),
    part = function(v, meanlog_v, sdlog_v) {
      exp(meanlog_v + sdlog_v^2 / 2) *
        stats::pnorm((log(v) - meanlog_v - sdlog_v^2) / sdlog_v)
    },
    density = function(v, meanlog_v, sdlog_v) {
      stats::dlnorm(v, meanlog_v, sdlog_v)
    }
  )
)

# The upper incomplete gamma function; a is 0 or below for a Frechet drift
# rate without a mean, which pgamma() does not take.
upper_gamma <- function(a, x) {
  n <- max(length(a), length(x))
  a <- rep(a, length.out = n)
  x <- rep(x, length.out = n)
  out <- numeric(n)
  # beyond 700 it is below the smallest number
  base <- a > 0
  gsl <- !base & x < 700
  out[base] <- gamma(a[base]) * stats::pgamma(x[base], a[base],
                                              lower.tail = FALSE)
  if (any(gsl)) {
    out[gsl] <- gsl::gamma_inc(a[gsl], x[gsl])
  }
  out
}

# list(pdf, cdf) of the finishing time, as dMRrace() takes them. With
# posdrift the drift rate is a normal one truncated at 0.
lba_accumulator <- function(distribution, posdrift = FALSE) {
  drift <- LBA_DRIFT[[distribution]]
  parts <- function(rt, A, b, t0, ...) {
    t <- rt - t0
    # nothing has finished by t0
    began <- !is.na(t) & t > 0
    t[!began] <- 1
    low <- (b - A) / t
    high <- b / t
    risen <- drift$part(high, ...) - drift$part(low, ...)
    share <- if (posdrift) {
      pmax(stats::pnorm(list(...)$mean_v / list(...)$sd_v), 1e-10)
    } else {
      1
    }
    list(t = t, began = began, low = low, high = high, risen = risen,
         share = share, point = A < 1e-10)
  }
  pdf <- function(rt, A, b, t0, ...) {
    p <- parts(rt, A, b, t0, ...)
    out <- p$risen / A
    out[p$point] <- (p$high / p$t * drift$density(p$high, ...))[p$point]
    out[!is.finite(out)] <- 0
    pmax(out / p$share, 0) * p$began
  }
  cdf <- function(rt, A, b, t0, ...) {
    p <- parts(rt, A, b, t0, ...)
    waiting <- (b * drift$cdf(p$high, ...) -
                  (b - A) * drift$cdf(p$low, ...) - p$t * p$risen) / A
    waiting[p$point] <- drift$cdf(p$high, ...)[p$point]
    pmin(pmax((1 - waiting) / p$share, 0), 1) * p$began
  }
  list(pdf = pdf, cdf = cdf)
}

# posdrift is the only option of a distribution here.
lba_posdrift <- function(args.dist, distribution) {
  if (length(setdiff(names(args.dist),
                     if (distribution == "norm") "posdrift")) > 0) {
    stop("args.dist can only hold posdrift, for distribution = \"norm\".",
         call. = FALSE)
  }
  distribution == "norm" && !isFALSE(args.dist$posdrift)
}
