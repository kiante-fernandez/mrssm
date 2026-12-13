#' The Multi-Response Linear Ballistic Accumulator (MR-LBA)
#'
#' Density and random generation functions for the multi-response LBA model,
#' in which `k` of the response alternatives are selected in order and each
#' selection has a response time. The arguments are those of the LBA in
#' \pkg{rtdists} (see [rtdists::dLBA()]). The mean drift rates can change
#' between selections.
#'
#' @inheritParams MRRDM
#' @param ... two *named* drift rate parameters depending on `distribution`
#'   (e.g., `mean_v` and `sd_v` for `distribution == "norm"`). The parameters
#'   can either be given as a numeric vector or a list. If a numeric vector
#'   is passed each element of the vector corresponds to one accumulator. If
#'   a list is passed each list element corresponds to one accumulator,
#'   allowing trialwise drift rates. See Details.
#' @param gamma strength of the competition between the accumulators that
#'   are still racing, applied to `mean_v`. One value, or one value per
#'   selection. Default is 0 (independent accumulators). Needs
#'   `distribution = "norm"`.
#' @param drift_fun function that gives the mean drift rates of a selection
#'   from `mean_v` and the selections made before it, for a rule of your own
#'   by which the drift rates depend on how the race goes. Default is `NULL`:
#'   the mean drift rates are those in `mean_v`. Needs
#'   `distribution = "norm"`. See Details.
#' @param distribution character specifying the distribution of the drift
#'   rate of a single accumulator. Possible values are
#'   `c("norm", "gamma", "frechet", "lnorm")`, default is `"norm"`.
#' @param args.dist list of optional further arguments to the distribution
#'   functions: `posdrift` for `distribution == "norm"` (default `TRUE`: the
#'   drift rate is positive, a normal distribution truncated at 0, see
#'   [rtdists::dlba_norm()]). `robust` of \pkg{rtdists} is not taken.
#'
#' @details The MR-LBA is a race between linear ballistic accumulators, one
#'   per response alternative. The first accumulator to reach its threshold
#'   is the first selection, and the others keep racing for the later
#'   selections.
#'
#'   The following arguments are allowed as `...` drift rate parameters:
#'   * `mean_v`, `sd_v`: mean and standard deviation of the normal
#'     distribution of the drift rate (`norm`).
#'   * `shape_v`, and `rate_v` or `scale_v`: shape and rate (or scale) of the
#'     gamma distribution (`gamma`).
#'   * `shape_v`, `scale_v`: shape and scale of the Frechet distribution
#'     (`frechet`).
#'   * `meanlog_v`, `sdlog_v`: mean and standard deviation of the lognormal
#'     distribution on the log scale (`lnorm`).
#'
#'   The other parameters are given as in \pkg{rtdists}: `A` and `b` are a
#'   numeric vector (recycled to the number of trials) for values that all
#'   accumulators share, or a `list` of such vectors with one element per
#'   accumulator. Unlike in \pkg{rtdists}, `t0` cannot differ between the
#'   accumulators.
#'
#'   \subsection{Accumulators that a selection leaves unchanged}{
#'   With drift rate parameters as above, `gamma = 0` and no `drift_fun`, the
#'   accumulators are independent and keep racing unchanged after a
#'   selection. With one selection per trial the functions give the same
#'   values as [rtdists::dLBA()] and [rtdists::rLBA()].
#'
#'   In the notation of the section "The likelihood" of [MRRDM], where it is
#'   derived (Equation 8), the density of the selections
#'   \eqn{\mathbf{c} = (c_1, \ldots, c_k)} at the decision times
#'   \eqn{T_r = RT_r - t_0} is
#'   \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k} f_{c_r}(T_r)
#'     \prod_{j \notin \mathcal{S}_k} S_j(T_k),
#'     \quad 0 < T_1 < \cdots < T_k,}
#'   where \eqn{f_j} and \eqn{S_j = 1 - F_j} are the density and the survival
#'   function of the finishing time of LBA accumulator \eqn{j} (Brown &
#'   Heathcote, 2008; see [rtdists::dlba_norm()]), and \eqn{\mathcal{S}_k} is
#'   the set of selected accumulators. The package computes \eqn{f_j} and
#'   \eqn{S_j} itself, for each distribution of the drift rate: they are the
#'   functions of \pkg{rtdists}, in a form that stays accurate long after an
#'   accumulator is sure to have finished and when `A` is 0 or equal to
#'   `b`.}
#'
#'   \subsection{Drift rates that change between selections}{
#'   With `distribution = "norm"`, the mean drift rates can change after each
#'   selection, in the three ways of [dMRRDM()]:
#'   * An element of the list `mean_v` can be a matrix with one row per trial
#'     (or one row, for all trials) and one column per selection: the mean
#'     drift rate of that accumulator while the first, second, ... selection
#'     is being made.
#'   * With `gamma` different from 0, the racing accumulators compete: the
#'     mean drift rate of an accumulator is its value in `mean_v` minus
#'     `gamma` times the highest value in `mean_v` among the *other*
#'     accumulators that are still racing. An accumulator with no competitor
#'     left keeps its mean drift rate.
#'   * `drift_fun` is a rule of your own: a function
#'     `function(v, i, racing, response, rt)` that returns the mean drift
#'     rates of selection `i`, as a matrix with one row per trial and one
#'     column per accumulator. It is called as described for [dMRRDM()], with
#'     the values in `mean_v` as `v`, by `dMRLBA` with the observed
#'     selections and by `rMRLBA` with the selections simulated so far.
#'     `gamma`, if not 0, is applied to what it returns.
#'
#'   An accumulator draws its drift rate once, at the start of the trial, and
#'   keeps its deviation from the mean for the whole trial. A selection
#'   changes only the mean: an accumulator that is still racing goes on from
#'   the evidence it has, at its mean drift rate for the next selection plus
#'   the deviation it drew. Its path is one straight piece per selection.
#'
#'   The density of a trial has a closed form (Fernandez, manuscript). It is
#'   the density above, with the density and the survival function of an
#'   accumulator whose mean drift rate changed at the earlier selections:
#'   \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k}
#'     f_{c_r}(T_r \mid T_1, \ldots, T_{r-1})
#'     \prod_{j \notin \mathcal{S}_k} S_j(T_k \mid T_1, \ldots, T_{k-1}).}
#'   Let \eqn{\mu_j(t)} be the mean drift rate of accumulator \eqn{j} at
#'   decision time \eqn{t} and \eqn{V_j(t) = \int_0^t \mu_j(u)\,du} what the
#'   mean drift rates have added by then, with \eqn{s} for `sd_v`. An
#'   accumulator that starts at \eqn{x} with the deviation \eqn{\varepsilon}
#'   has the evidence \eqn{x + \varepsilon t + V_j(t)}, which is highest at
#'   a change or at \eqn{t}, so
#'   \deqn{S_j(t \mid T_1, \ldots, T_m) = \frac{1}{A} \int_0^A
#'     \Phi\!\left(\min_{u \in \{T_1, \ldots, T_m, t\}}
#'     \frac{b - x - V_j(u)}{s\,u}\right) dx.}
#'   The minimum is one of a few straight lines in \eqn{x}, so the integral
#'   is a sum of terms \eqn{z\Phi(z) + \phi(z)}. The density is that of
#'   Brown and Heathcote (2008) with \eqn{V_j(t)} in place of the distance
#'   covered and an upper limit \eqn{U_j(t) \le A} on the start point:
#'   \deqn{f_j(t \mid T_1, \ldots, T_m) = \frac{1}{A} \left[
#'     \mu_j(t) \{\Phi(z_0) - \Phi(z_U)\} + s \{\phi(z_U) - \phi(z_0)\}
#'     \right], \quad z_x = \frac{b - x - V_j(t)}{s\,t},}
#'   where \eqn{U_j(t)} is the highest start point in \eqn{[0, A]} from which
#'   the accumulator is at the threshold for the first time at \eqn{t}. When
#'   the mean drift rate does not change, \eqn{U_j(t) = A} and these are the
#'   functions of the LBA.
#'
#'   With `posdrift` (the default, see [rtdists::dlba_norm()]) the drift rate
#'   that an accumulator draws at the start of the trial, for the first
#'   selection, is positive, as in the LBA. It keeps that deviation, so its
#'   drift rate for a later selection is not positive if the mean falls far
#'   enough. Such an accumulator does not finish unless a later selection
#'   raises its mean again. The functions above are then those of a
#'   deviation that is bounded below, at minus the mean drift rate of the
#'   first selection. `args.dist` can hold only `posdrift` here.
#'
#'   `sd_v` cannot change between selections. Two selections at the same RT
#'   have no density, and `NA` is returned for such a trial with a warning.
#'   The other distributions have no mean for a selection to change, so
#'   `gamma` and `drift_fun` are an error with them.}
#'
#'   \subsection{Resetting the accumulators}{
#'   With `reset`, a selection sets the evidence of every accumulator that is
#'   still racing to the given value, and each selection is a new race that
#'   starts when the one before ends: the accumulators rise from `reset` at a
#'   newly drawn drift rate, and keep nothing. With
#'   \eqn{\Delta_r = T_r - T_{r-1}} the duration of selection \eqn{r}
#'   (\eqn{T_0 = 0}) and \eqn{R_r} the set of accumulators still racing after
#'   it, the density is then
#'   \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k} \left[
#'     f_{c_r}^{(r)}(\Delta_r) \prod_{j \in R_r} S_j^{(r)}(\Delta_r) \right],}
#'   where \eqn{f_j^{(1)}} and \eqn{S_j^{(1)}} are the functions of the LBA,
#'   and for \eqn{r \ge 2} they are those of an LBA accumulator that starts
#'   at `reset` (no start point variability) with the threshold `b`. With
#'   `distribution = "norm"`, a matrix in `mean_v` or `sd_v`, `gamma` and
#'   `drift_fun` then give the parameters of the drift rate drawn for each
#'   selection.}
#'
#'   A trial can have fewer selections than `rt` has columns (`NA`), and a
#'   `deadline` at which it was stopped, as described for [dMRRDM()].
#'
#' @return `dMRLBA` returns the density of each trial (a vector with one
#'   element per row of `rt`). `rMRLBA` returns a `data.frame` with one row
#'   per trial and columns `rt_1`, ..., `rt_k` and `response_1`, ...,
#'   `response_k`. A selection that never happens (an accumulator whose drift
#'   rate is not positive never finishes) is `NA`.
#'
#' @references
#' Brown, S. D., & Heathcote, A. (2008). The simplest complete model of choice
#' response time: Linear ballistic accumulation. *Cognitive Psychology*,
#' 57(3), 153-178. \doi{10.1016/j.cogpsych.2007.12.002}
#'
#' Fernandez, K. A. Generalizing the linear ballistic accumulator to drift
#' rates that change during a decision. Manuscript.
#'
#' @seealso [rtdists::dLBA()] for the LBA with one response per trial,
#'   [dMRRDM()] for the multi-response racing diffusion model, and [dMRrace()]
#'   for a race between accumulators of your own.
#'
#' @examples
#' ## generate random MR-LBA data: 3 of 4 accumulators are selected per trial
#' rt1 <- rMRLBA(500, k = 3, A = 0.5, b = 1, t0 = 0.5,
#'               mean_v = c(2.4, 1.6, 1.2, 0.8), sd_v = 1)
#' head(rt1)
#' prop.table(table(rt1$response_1))
#'
#' # original parameters have 'high' log-likelihood:
#' sum(log(dMRLBA(rt1, A = 0.5, b = 1, t0 = 0.5,
#'                mean_v = c(2.4, 1.6, 1.2, 0.8), sd_v = 1)))
#'
#' # other distributions of the drift rate:
#' rt2 <- rMRLBA(500, k = 2, A = 0.5, b = 1, t0 = 0.5, shape_v = c(2, 1, 1),
#'               rate_v = 1, distribution = "gamma")
#' sum(log(dMRLBA(rt2, A = 0.5, b = 1, t0 = 0.5, shape_v = c(2, 1, 1),
#'                rate_v = 1, distribution = "gamma", silent = TRUE)))
#'
#' ## drift rates that change between selections
#' # the accumulators that are still racing compete:
#' rt3 <- rMRLBA(500, k = 3, A = 0.5, b = 1, t0 = 0.5,
#'               mean_v = c(2.4, 1.6, 1.2, 0.8), sd_v = 1, gamma = 0.5)
#' sum(log(dMRLBA(rt3, A = 0.5, b = 1, t0 = 0.5,
#'                mean_v = c(2.4, 1.6, 1.2, 0.8), sd_v = 1, gamma = 0.5,
#'                silent = TRUE)))
#'
#' # a mean drift rate for each of two selections (accumulator 2):
#' mean_v <- list(2.4, matrix(c(0.8, 2.6), 1), 1.2)
#' rt4 <- rMRLBA(500, k = 2, A = 0.5, b = 1, t0 = 0.5, mean_v = mean_v,
#'               sd_v = 1)
#' sum(log(dMRLBA(rt4, A = 0.5, b = 1, t0 = 0.5, mean_v = mean_v, sd_v = 1,
#'                silent = TRUE)))
#'
#' # a rule of your own: the mean drift rates are divided by those of the
#' # accumulators that are still racing
#' normalize <- function(v, i, racing, response, rt) {
#'   3 * v / (0.5 + rowSums(v * racing))
#' }
#' rt5 <- rMRLBA(500, k = 2, A = 0.5, b = 1, t0 = 0.5,
#'               mean_v = c(2.4, 1.6, 1.2), sd_v = 1, drift_fun = normalize)
#' sum(log(dMRLBA(rt5, A = 0.5, b = 1, t0 = 0.5, mean_v = c(2.4, 1.6, 1.2),
#'                sd_v = 1, drift_fun = normalize, silent = TRUE)))
#'
#' @name MRLBA
NULL

lba_dots <- function(dots, distribution) {
  if (is.null(names(dots)) || any(names(dots) == "")) {
    stop("... arguments need to be named.", call. = FALSE)
  }
  if (distribution == "gamma" && all(c("rate_v", "scale_v") %in% names(dots))) {
    stop("rate_v and scale_v cannot both be given.", call. = FALSE)
  }
  if (distribution == "gamma" && "scale_v" %in% names(dots)) {
    dots$rate_v <- rapply(list(dots$scale_v), function(x) 1 / x,
                          how = "replace")[[1]]
  }
  need <- switch(distribution,
                 norm = c("mean_v", "sd_v"),
                 gamma = c("shape_v", "rate_v"),
                 frechet = c("shape_v", "scale_v"),
                 lnorm = c("meanlog_v", "sdlog_v"))
  if (!all(need %in% names(dots))) {
    stop(paste(need, collapse = " and "), " need to be passed for ",
         "distribution = \"", distribution, "\"", call. = FALSE)
  }
  unused <- setdiff(names(dots),
                    c(need, if (distribution == "gamma") "scale_v"))
  if (length(unused) > 0) {
    stop("unused argument", if (length(unused) > 1) "s", ": ",
         paste(unused, collapse = ", "), call. = FALSE)
  }
  dots[need]
}

# The LBA with normal drift rates when the mean drift rates change between
# selections. An accumulator keeps its deviation from the mean for the
# trial, so the density has a closed form. Below, `tt` holds the decision
# times of the changes and, last, the time of evaluation, `rate` the mean
# drift rate up to each, and `lambda` the lower bound of the deviation.

# What the mean drift rates have added by each time.
kept_moved <- function(tt, rate) {
  out <- rate * (tt - cbind(0, tt[, -ncol(tt), drop = FALSE]))
  for (i in seq_len(ncol(tt))[-1]) {
    out[, i] <- out[, i] + out[, i - 1]
  }
  out
}

# The start point from which a path is at b at time i and at time j > i.
# From a lower start point the path is at b first at time j.
kept_crossing <- function(tt, moved, b, i, j) {
  b - (tt[, j] * moved[, i] - tt[, i] * moved[, j]) / (tt[, j] - tt[, i])
}

kept_pdf <- function(tt, rate, A, b, sd, lambda) {
  q <- ncol(tt)
  t <- tt[, q]
  moved <- kept_moved(tt, rate)
  at <- moved[, q]
  # the start points up to `upper` are at b for the first time at t
  upper <- b - at - lambda * t
  for (i in seq_len(q - 1)) {
    upper <- pmin(upper, kept_crossing(tt, moved, b, i, q))
  }
  top <- pmax(pmin(A, upper), 0)
  z <- function(x) (b - x - at) / (t * sd)
  out <- (rate[, q] * (pnorm(z(0)) - pnorm(z(top))) +
            sd * (dnorm(z(top)) - dnorm(z(0)))) / A
  point <- A < 1e-10
  out[point] <- ((upper > 0) * dnorm(z(0)) * (rate[, q] + (b - at) / t) /
                   (t * sd))[point]
  pmax(out / pmax(pnorm(-lambda / sd), 1e-10), 0)
}

kept_surv <- function(tt, rate, A, b, sd, lambda) {
  q <- ncol(tt)
  moved <- kept_moved(tt, rate)
  z <- function(x, i) (b - x - moved[, i]) / (sd * tt[, i])
  below <- pnorm(lambda / sd)
  # above `top` the deviation that stays below b is not above lambda
  top <- do.call(pmin, lapply(seq_len(q), function(i) {
    b - moved[, i] - lambda * tt[, i]
  }))
  top <- pmax(pmin(A, top), 0)
  integral <- function(z) z * pnorm(z) + dnorm(z)
  area <- numeric(nrow(tt))
  for (i in seq_len(q)) {
    # the start points from which time i is the one that binds
    lo <- numeric(nrow(tt))
    hi <- top
    for (j in seq_len(q)[-i]) {
      x <- kept_crossing(tt, moved, b, min(i, j), max(i, j))
      if (j > i) {
        lo <- pmax(lo, x)
      } else {
        hi <- pmin(hi, x)
      }
    }
    own <- which(hi > lo)
    area[own] <- area[own] + (sd * tt[, i] * (integral(z(lo, i)) -
                                                integral(z(hi, i))))[own]
  }
  out <- (area - top * below) / A
  point <- A < 1e-10
  lowest <- do.call(pmin, lapply(seq_len(q), function(i) z(0, i)))
  out[point] <- (pnorm(lowest) - below)[point]
  pmin(pmax(out / pmax(pnorm(-lambda / sd), 1e-10), 0), 1)
}

kept_pars <- function(A, b, t0, dots, gamma, drift_fun, reset, nn, k,
                      silent) {
  pars <- race_pars(c(list(A = A, b = b, t0 = t0), dots), names(dots), nn,
                    silent, k)
  if (is.list(pars$sd_v) && is.null(reset)) {
    stop("sd_v cannot change between selections without reset: an ",
         "accumulator keeps its drift rate deviation.", call. = FALSE)
  }
  if (any(pars$b < pars$A)) {
    stop("b cannot be smaller than A!", call. = FALSE)
  }
  pars$rule <- drift_rule(pars$mean_v, gamma, drift_fun, k)
  if (!is.null(reset)) {
    pars$reset <- reset_matrix(reset, pars)
  }
  pars
}

kept_race <- function(rt, response, A, b, t0, dots, st0, gamma, drift_fun,
                      reset, deadline, posdrift, silent) {
  data <- trials(rt, response, deadline)
  response <- data$response
  nn <- nrow(response)
  k <- ncol(response)
  pars <- kept_pars(A, b, t0, dots, gamma, drift_fun, reset, nn, k, silent)
  n_v <- ncol(pars$b)
  unselected <- !selected(response, n_v)
  drift <- observed_drift(pars$rule, response, data$rt, n_v)
  if (!is.null(reset)) {
    # every selection is a race of its own, with a new drift rate
    lba <- lba_accumulator("norm", posdrift)
    races <- reset_density(
      data, list(A = pars$A, b = pars$b, t0 = pars$t0, mean_v = drift,
                 sd_v = pars$sd_v),
      pars$reset, lba$pdf, lba$cdf
    )
    return(with_st0(function(rt, i) row_prod(races(rt, i)),
                    cbind(data$rt, data$end), st0, pars$t0[, 1]))
  }
  # with posdrift the drift rate of the first selection is positive
  lambda <- if (posdrift) -drift[[1]] else pars$b * 0 - Inf
  stages <- data$made + data$censored
  accumulator <- function(f, tt, trial, acc) {
    at <- cbind(trial, acc)
    rate <- vapply(drift[seq_len(ncol(tt))], function(x) x[at],
                   numeric(length(trial)))
    f(tt, matrix(rate, length(trial)), pars$A[at], pars$b[at],
      pars$sd_v[at], lambda[at])
  }
  density <- function(rt, i) {
    time <- rt - pars$t0[i, 1]
    out <- as.numeric(data$made[i] == 0)
    # nothing happens before t0
    began <- time[cbind(seq_along(i), ifelse(out == 1, k + 1, 1))] > 0
    out[began] <- 1
    for (j in seq_len(k)) {
      rows <- which(began & data$made[i] >= j)
      if (length(rows) > 0) {
        out[rows] <- out[rows] * accumulator(
          kept_pdf, time[rows, seq_len(j), drop = FALSE], i[rows],
          response[i[rows], j]
        )
      }
    }
    for (j in unique(stages[i][began])) {
      for (acc in seq_len(n_v)) {
        rows <- which(began & stages[i] == j & unselected[i, acc])
        if (length(rows) > 0) {
          out[rows] <- out[rows] * accumulator(
            kept_surv, time[rows, c(seq_len(j - 1), k + 1), drop = FALSE],
            i[rows], acc
          )
        }
      }
    }
    out
  }
  without_ties(density, data, st0, pars$t0[, 1])
}

r_kept_race <- function(n, k, A, b, t0, dots, st0, gamma, drift_fun, reset,
                        posdrift, silent) {
  check_k(k, max(lengths(dots)))
  pars <- kept_pars(A, b, t0, dots, gamma, drift_fun, reset, n, k, silent)
  check_st0(st0)
  n_v <- ncol(pars$b)
  # drift_fun gets RTs that include it
  nondecision <- pars$t0[, 1] + stats::runif(n, 0, rep(st0, length.out = n))
  x <- matrix(stats::runif(n * n_v, 0, pars$A), n, n_v)
  deviation <- NULL
  slope <- NULL
  draw <- function(i, racing, response, rt) {
    mean_v <- pars$rule(i, racing, response, rt + nondecision)
    if (i == 1 || !is.null(reset)) {
      sd_v <- if (is.list(pars$sd_v)) pars$sd_v[[i]] else pars$sd_v
      deviation <<- r_drift_norm(mean_v, sd_v, posdrift) - mean_v
    }
    slope <<- mean_v + deviation
    # a drift rate of 0 or below does not finish
    (pars$b - x) / pmax(slope, 0)
  }
  after <- function(i, racing, gap) {
    x <<- if (is.null(reset)) x + slope * gap else pars$reset
  }
  sim <- select_k(n, k, n_v, draw, after)
  race_frame(sim$rt + nondecision, sim$response, 0)
}

r_drift_norm <- function(mean_v, sd_v, posdrift) {
  len <- length(mean_v)
  if (!posdrift) {
    return(stats::rnorm(len, mean_v, sd_v))
  }
  # truncated at 0, in logs: the share above 0 can underflow
  above <- stats::pnorm(0, mean_v, sd_v, lower.tail = FALSE, log.p = TRUE)
  stats::qnorm(log(stats::runif(len)) + above, mean_v, sd_v,
               lower.tail = FALSE, log.p = TRUE)
}

#' @rdname MRLBA
#' @export
dMRLBA <- function(rt, response, A, b, t0, ..., st0 = 0, gamma = 0,
                   drift_fun = NULL, reset = NULL, deadline = NA,
                   distribution = c("norm", "gamma", "frechet", "lnorm"),
                   args.dist = list(), silent = FALSE) {
  distribution <- match.arg(distribution)
  dots <- lba_dots(list(...), distribution)
  if (any_ad(A, b, t0, dots, st0, gamma, reset)) {
    stop("dMRLBA cannot be differentiated: its LBA functions do not take ",
         "the AD type of RTMB.", call. = FALSE)
  }
  posdrift <- lba_posdrift(args.dist, distribution)
  if (lba_changing(dots, gamma, drift_fun, distribution)) {
    return(kept_race(rt, response, A = A, b = b, t0 = t0, dots = dots,
                     st0 = st0, gamma = gamma, drift_fun = drift_fun,
                     reset = reset, deadline = deadline,
                     posdrift = posdrift, silent = silent))
  }
  lba <- lba_accumulator(distribution, posdrift)
  mr_race(rt, response, pars = c(list(A = A, b = b, t0 = t0), dots),
          drift = names(dots), pdf = lba$pdf, cdf = lba$cdf, st0 = st0,
          reset = reset, deadline = deadline, silent = silent)
}

# Do the drift rates change between selections? Only a normal drift rate
# has a mean for gamma and drift_fun to change, and a density when it does.
lba_changing <- function(dots, gamma, drift_fun, distribution) {
  if (distribution != "norm") {
    if (changing(NULL, gamma, drift_fun)) {
      stop("gamma and drift_fun need distribution = \"norm\".",
           call. = FALSE)
    }
    return(FALSE)
  }
  changing(unlist(lapply(dots, as.list), recursive = FALSE), gamma,
           drift_fun)
}

#' @rdname MRLBA
#' @export
rMRLBA <- function(n, k, A, b, t0, ..., st0 = 0, gamma = 0, drift_fun = NULL,
                   reset = NULL,
                   distribution = c("norm", "gamma", "frechet", "lnorm"),
                   args.dist = list(), silent = FALSE) {
  distribution <- match.arg(distribution)
  dots <- lba_dots(list(...), distribution)
  posdrift <- lba_posdrift(args.dist, distribution)
  if (lba_changing(dots, gamma, drift_fun, distribution)) {
    return(r_kept_race(n, k, A = A, b = b, t0 = t0, dots = dots, st0 = st0,
                       gamma = gamma, drift_fun = drift_fun, reset = reset,
                       posdrift = posdrift, silent = silent))
  }
  pars <- race_pars(c(list(A = A, b = b, t0 = t0), dots),
                    drift = names(dots), nn = n, silent = silent)
  len <- length(pars$A)
  draw <- function(start = stats::runif(len, 0, pars$A)) {
    drift <- switch(
      distribution,
      norm = r_drift_norm(pars$mean_v, pars$sd_v, posdrift),
      gamma = stats::rgamma(len, shape = pars$shape_v, rate = pars$rate_v),
      frechet = pars$scale_v * (-log(stats::runif(len)))^(-1 / pars$shape_v),
      lnorm = stats::rlnorm(len, pars$meanlog_v, pars$sdlog_v)
    )
    # a drift rate of 0 or below never finishes
    matrix((pars$b - start) / pmax(drift, 0), n)
  }
  race_sim(n, k, pars, draw, st0, reset)
}
