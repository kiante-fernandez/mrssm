# One LBA accumulator, for any distribution of the drift rate d. With G its
# cdf and M(v) = E[d; d <= v] its partial mean, the finishing time has
#   density   (M(b / t) - M((b - A) / t)) / A
#   survival  (b G(b / t) - (b - A) G((b - A) / t)) / A - t * density.
# Lower tails only: a density below about 1e-16 is not resolved.

# For v >= 0 and the two parameters of each distribution.
LBA_DRIFT <- list(
  norm = list(
    cdf = function(v, mean_v, sd_v) stats::pnorm(v, mean_v, sd_v),
    part = function(v, mean_v, sd_v) {
      z <- (v - mean_v) / sd_v
      mean_v * stats::pnorm(z) - sd_v * stats::dnorm(z)
    },
    density = function(v, mean_v, sd_v) stats::dnorm(v, mean_v, sd_v),
    # the share of the drift rates above 0, for posdrift
    positive = function(mean_v, sd_v) stats::pnorm(mean_v / sd_v)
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

# Upper incomplete gamma function, also for a <= 0 (a Frechet shape <= 1).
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

# list(pdf, cdf) of the finishing time, as dMRrace() takes them.
lba_accumulator <- function(distribution, posdrift = FALSE) {
  drift <- LBA_DRIFT[[distribution]]
  parts <- function(rt, A, b, t0, ...) {
    check_b(A, b)
    t <- rt - t0
    # nothing has finished by t0
    began <- !is.na(t) & t > 0
    t[!began] <- 1
    low <- (b - A) / t
    high <- b / t
    risen <- drift$part(high, ...) - drift$part(low, ...)
    share <- if (posdrift) pmax(drift$positive(...), 1e-10) else 1
    list(t = t, began = began, low = low, high = high, risen = risen,
         share = share, point = A < 1e-10)
  }
  pdf <- function(rt, A, b, t0, ...) {
    p <- parts(rt, A, b, t0, ...)
    out <- p$risen / A
    if (any(p$point)) {
      out[p$point] <- (p$high / p$t * drift$density(p$high, ...))[p$point]
    }
    out[!is.finite(out)] <- 0
    pmax(out / p$share, 0) * p$began
  }
  cdf <- function(rt, A, b, t0, ...) {
    p <- parts(rt, A, b, t0, ...)
    slower <- drift$cdf(p$high, ...)
    waiting <- (b * slower - (b - A) * drift$cdf(p$low, ...) -
                  p$t * p$risen) / A
    waiting[p$point] <- slower[p$point]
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
