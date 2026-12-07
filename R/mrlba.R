#' The Multi-Response Linear Ballistic Accumulator (MR-LBA)
#'
#' Density and random generation functions for the multi-response LBA model,
#' in which `k` of the response alternatives are selected in order and each
#' selection has a response time. The arguments are those of the LBA in
#' \pkg{rtdists} (see [rtdists::dLBA()]).
#'
#' @inheritParams MRRDM
#' @param A start point interval or evidence in accumulator before beginning
#'   of decision process. Start point varies from trial to trial in the
#'   interval \[0, `A`\] (uniform distribution).
#' @param ... two *named* drift rate parameters depending on `distribution`
#'   (e.g., `mean_v` and `sd_v` for `distribution == "norm"`). The parameters
#'   can either be given as a numeric vector or a list. If a numeric vector
#'   is passed each element of the vector corresponds to one accumulator. If
#'   a list is passed each list element corresponds to one accumulator,
#'   allowing trialwise drift rates. See Details.
#' @param distribution character specifying the distribution of the drift
#'   rate of a single accumulator. Possible values are
#'   `c("norm", "gamma", "frechet", "lnorm")`, default is `"norm"`.
#' @param args.dist list of optional further arguments to the distribution
#'   functions (i.e., `posdrift` or `robust` for `distribution == "norm"`, see
#'   [rtdists::dlba_norm()]).
#'
#' @details The MR-LBA is a race between independent linear ballistic
#'   accumulators, one per response alternative. The first accumulator to
#'   reach its threshold is the first selection, and the others keep racing,
#'   unchanged, for the later selections. The density of a trial is therefore
#'   the product of the finishing-time densities of the selected accumulators
#'   at their RTs and of the probabilities that the other accumulators have
#'   not finished by the last RT. With one selection per trial the functions
#'   give the same values as [rtdists::dLBA()] and [rtdists::rLBA()].
#'
#'   With `reset`, a selection sets the evidence of every accumulator that is
#'   still racing to the given value, and each selection is a new race that
#'   starts when the one before ends: the accumulators rise from `reset` at a
#'   newly drawn drift rate.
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
#' @seealso [rtdists::dLBA()] for the LBA with one response per trial, and
#'   [dMRRDM()] for the multi-response racing diffusion model.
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
#' @name MRLBA
NULL

# The drift rate parameters in ... for a distribution, checked as in rtdists.
lba_dots <- function(dots, distribution) {
  if (is.null(names(dots)) || any(names(dots) == "")) {
    stop("... arguments need to be named.", call. = FALSE)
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
  # rtdists ignores other arguments in ...; here that would hide a mistake
  # such as passing gamma, which only the MR-RDM has
  unused <- setdiff(names(dots), c(need, "scale_v"))
  if (length(unused) > 0) {
    stop("unused argument", if (length(unused) > 1) "s", ": ",
         paste(unused, collapse = ", "), call. = FALSE)
  }
  dots[need]
}

#' @rdname MRLBA
#' @export
dMRLBA <- function(rt, response, A, b, t0, ..., st0 = 0, reset = NULL,
                   distribution = c("norm", "gamma", "frechet", "lnorm"),
                   args.dist = list(), silent = FALSE) {
  distribution <- match.arg(distribution)
  dots <- lba_dots(list(...), distribution)
  single <- function(prefix) {
    f <- getExportedValue("rtdists", paste0(prefix, "lba_", distribution))
    function(...) do.call(f, c(list(...), args.dist))
  }
  mr_race(rt, response, pars = c(list(A = A, b = b, t0 = t0), dots),
          drift = names(dots), pdf = single("d"), cdf = single("p"),
          st0 = st0, reset = reset, silent = silent)
}

#' @rdname MRLBA
#' @export
rMRLBA <- function(n, k, A, b, t0, ..., st0 = 0, reset = NULL,
                   distribution = c("norm", "gamma", "frechet", "lnorm"),
                   args.dist = list(), silent = FALSE) {
  distribution <- match.arg(distribution)
  dots <- lba_dots(list(...), distribution)
  pars <- race_pars(c(list(A = A, b = b, t0 = t0), dots),
                    drift = names(dots), nn = n, silent = silent)
  if (any(pars$b < pars$A)) {
    stop("b cannot be smaller than A!", call. = FALSE)
  }
  len <- length(pars$A)
  # the decision time of every accumulator: it starts uniformly in [0, A],
  # or at start, and rises at a newly drawn drift rate
  draw <- function(start = stats::runif(len, 0, pars$A)) {
    drift <- switch(
      distribution,
      norm = if (isFALSE(args.dist$posdrift)) {
        stats::rnorm(len, pars$mean_v, pars$sd_v)
      } else {
        # normal distribution truncated at 0, through its upper tail
        above <- stats::pnorm(0, pars$mean_v, pars$sd_v, lower.tail = FALSE)
        stats::qnorm(stats::runif(len) * above, pars$mean_v, pars$sd_v,
                     lower.tail = FALSE)
      },
      gamma = stats::rgamma(len, shape = pars$shape_v, rate = pars$rate_v),
      frechet = pars$scale_v * (-log(stats::runif(len)))^(-1 / pars$shape_v),
      lnorm = stats::rlnorm(len, pars$meanlog_v, pars$sdlog_v)
    )
    # as in rtdists, a drift rate that is not positive never finishes
    matrix((pars$b - start) / pmax(drift, 0), n)
  }
  if (is.null(reset)) {
    return(first_k(draw() + pars$t0, k, st0))
  }
  reset <- reset_matrix(reset, pars)
  sim <- select_k(n, k, ncol(reset), function(i, racing) {
    if (i == 1) draw() else draw(reset)
  })
  race_frame(sim$rt + pars$t0[, 1], sim$response, st0)
}
