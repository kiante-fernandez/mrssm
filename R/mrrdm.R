#' The Multi-Response Racing Diffusion Model (MR-RDM)
#'
#' Density and random generation functions for the multi-response racing
#' diffusion model, in which `k` of the response alternatives are selected in
#' order and each selection has a response time. The arguments are those of
#' the racing diffusion model in \pkg{rtdists} (see [rtdists::dRDM()]).
#'
#' @param rt matrix of RTs with one row per trial and one column per
#'   selection, in the order of the selections. A vector is taken as one
#'   selection per trial. Or for convenience also a `data.frame` with columns
#'   `rt_1`, `rt_2`, ... and `response_1`, `response_2`, ... (such as returned
#'   from `rMRRDM`), or with columns `rt` and `response` (such as returned from
#'   [rtdists::rRDM()]).
#' @param response integer matrix with the dimensions of `rt`: the accumulator
#'   selected at each RT. Cannot contain values larger than the number of
#'   accumulators, and an accumulator can be selected only once in a trial.
#'   First response/accumulator must receive value 1, second 2, and so forth.
#'   Ignored if `rt` is a `data.frame`.
#' @param n desired number of trials (scalar integer).
#' @param k number of selections in each trial (scalar integer).
#' @param A start point interval or evidence in accumulator before beginning
#'   of decision process. Start point varies from trial to trial in the
#'   interval \[0, `A`\] (uniform distribution). Needs to be 0 if the drift
#'   rates change between selections (see Details).
#' @param b response threshold. (`b` - `A`/2) is a measure of "response
#'   caution".
#' @param t0 non-decision time or response time constant (in seconds). One
#'   value, or one value per trial. A trial has one non-decision time, which
#'   is added once to all of its RTs.
#' @param v drift rate. Mean rate of evidence accumulation within a trial.
#'   See Details for drift rates that change between selections.
#' @param s within-trial standard deviation of the evidence accumulation
#'   process (i.e., the diffusion constant), scales `A`, `b`, and `v`. Needs
#'   to be fixed to a constant in most applications. Default is 1.
#' @param st0 variability of non-decision time, such that `t0` is uniformly
#'   distributed between `t0` and `t0` + `st0`. Default is 0. Can be
#'   trialwise, and will be recycled to the number of trials. The same
#'   non-decision time is added to all RTs of a trial.
#' @param gamma strength of the competition between the accumulators that
#'   are still racing. One value, or one value per selection. Default is 0
#'   (independent accumulators).
#' @param reset evidence to which the accumulators that are still racing are
#'   set after each selection: 0 for a full reset, or any other value below
#'   `b`. Given in the same way as `b`. Default is `NULL`: the accumulators
#'   are not reset and keep the evidence they have.
#' @param silent logical. Should the number of accumulators used be
#'   suppressed? Default is `FALSE` which prints the number of accumulators.
#'
#' @details The MR-RDM is a race between diffusion processes, one per
#'   response alternative, as in the racing diffusion model. The first
#'   accumulator to reach its threshold is the first selection, and the others
#'   keep racing for the later selections.
#'
#'   The parameters are given as in \pkg{rtdists}. `v` is a numeric vector
#'   with one drift rate per accumulator, or a `list` with one vector per
#'   accumulator, whose elements are the drift rates of that accumulator in
#'   each trial. Its length is the number of accumulators. `A`, `b`, and `s`
#'   are a numeric vector (recycled to the number of trials) for values that
#'   all accumulators share, or a `list` of such vectors with one element per
#'   accumulator. Unlike in \pkg{rtdists}, `t0` cannot differ between the
#'   accumulators.
#'
#'   \subsection{Accumulators that a selection leaves unchanged}{
#'   With drift rates as above and `gamma = 0`, the accumulators are
#'   independent and keep racing unchanged after a selection. The density of a
#'   trial is then the product of the finishing-time densities of the selected
#'   accumulators at their RTs and of the probabilities that the other
#'   accumulators have not finished by the last RT. With one selection per
#'   trial the functions give the same values as [rtdists::dRDM()] and
#'   [rtdists::rRDM()]. As there, an accumulator with a negative drift rate
#'   never finishes.}
#'
#'   \subsection{Drift rates that change between selections}{
#'   The drift rates can change after each selection in two ways.
#'
#'   An element of the list `v` can be a matrix with one row per trial (or one
#'   row, for all trials) and one column per selection: the drift rate of
#'   that accumulator while the first, second, ... selection is being made.
#'
#'   With `gamma` different from 0, the racing accumulators compete: the
#'   drift rate of an accumulator is its drift rate in `v` minus `gamma` times
#'   the highest drift rate in `v` among the *other* accumulators that are
#'   still racing. An accumulator with no competitor left keeps its drift
#'   rate. With `gamma = 1` an accumulator is driven by how much its drift
#'   rate exceeds its best competitor's.
#'
#'   In both cases an accumulator that is still racing carries the evidence it
#'   has into the next selection. The density has no closed form and is
#'   computed by numerical integration over that evidence, which is slower.
#'   This is available for accumulators that start at 0 (`A = 0`). A drift
#'   rate can be negative; such an accumulator can still finish,
#'   as a diffusion does. Two selections at the same RT have no density, and
#'   `NA` is returned for such a trial with a warning.}
#'
#'   \subsection{Resetting the accumulators}{
#'   With `reset`, a selection sets the evidence of every accumulator that is
#'   still racing to the given value, so each selection is a new race that
#'   starts when the one before ends. `reset = 0` starts every race from
#'   nothing; another value (for example the mean start point `A / 2`, or a
#'   value close to `b`) lets the later selections start from there. The first
#'   selection is not affected. The density has a closed form, also when the
#'   drift rates change between selections.}
#'
#' @return `dMRRDM` returns the density of each trial (a vector with one
#'   element per row of `rt`). `rMRRDM` returns a `data.frame` with one row
#'   per trial and columns `rt_1`, ..., `rt_k` and `response_1`, ...,
#'   `response_k`. A selection that never happens (possible only with negative
#'   drift rates) is `NA`.
#'
#' @references
#' Fernandez, K. A., Callaway, F., Karmarkar, U. R., & Krajbich, I.
#' Rank-order preferences are not quickly accessible. Manuscript.
#'
#' Tillman, G., Van Zandt, T., & Logan, G. D. (2020). Sequential sampling
#' models without random between-trial variability: The racing diffusion model
#' of speeded decision making. *Psychonomic Bulletin & Review*, 27(5),
#' 911-936. \doi{10.3758/s13423-020-01719-6}
#'
#' @seealso [rtdists::dRDM()] for the racing diffusion model with one response
#'   per trial.
#'
#' @examples
#' ## generate random MR-RDM data: 3 of 4 accumulators are selected per trial
#' v <- c(2.4, 1.6, 1.2, 0.8)
#' rt1 <- rMRRDM(500, k = 3, A = 0.5, b = 1, t0 = 0.5, v = v)
#' head(rt1)
#' prop.table(table(rt1$response_1))
#'
#' # original parameters have 'high' log-likelihood:
#' sum(log(dMRRDM(as.matrix(rt1[1:3]), as.matrix(rt1[4:6]),
#'                A = 0.5, b = 1, t0 = 0.5, v = v)))
#'
#' # data can also be passed as data.frame:
#' sum(log(dMRRDM(rt1, A = 0.5, b = 1, t0 = 0.5, v = v)))
#'
#' # with one selection per trial the model is the RDM of rtdists:
#' rt2 <- rMRRDM(500, k = 1, A = 0.5, b = 1, t0 = 0.5, v = c(2.4, 1.6))
#' all.equal(
#'   dMRRDM(rt2, A = 0.5, b = 1, t0 = 0.5, v = c(2.4, 1.6), silent = TRUE),
#'   rtdists::dRDM(rt2$rt_1, rt2$response_1, A = 0.5, b = 1, t0 = 0.5,
#'                 v = c(2.4, 1.6), silent = TRUE)
#' )
#'
#' ## an application: choosing 2 of 4 items whose values differ between trials
#' values <- matrix(runif(100 * 4), 100, 4)
#'
#' # the drift rate of an item is 3 times its value:
#' # a list with one vector of trialwise drift rates per accumulator
#' v <- lapply(1:4, function(i) 3 * values[, i])
#' rt3 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v)
#' sum(log(dMRRDM(rt3, A = 0, b = 1.5, t0 = 0.2, v = v, silent = TRUE)))
#'
#' # a scaler of 3 for the first selection and 2 for the second:
#' # a list with one trials x selections matrix per accumulator
#' v <- lapply(1:4, function(i) outer(values[, i], c(3, 2)))
#' rt4 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v)
#' sum(log(dMRRDM(rt4, A = 0, b = 1.5, t0 = 0.2, v = v, silent = TRUE)))
#'
#' # and the items that are still racing compete:
#' rt5 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5)
#' sum(log(dMRRDM(rt5, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5,
#'                silent = TRUE)))
#'
#' # and the items that are still racing start again from 0.5 after each
#' # selection:
#' rt6 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5,
#'               reset = 0.5)
#' sum(log(dMRRDM(rt6, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5,
#'                reset = 0.5, silent = TRUE)))
#'
#' @name MRRDM
NULL

# Do the drift rates change between selections? They do if v has a drift rate
# per selection (a matrix) or the racing accumulators compete.
changing <- function(v, gamma) {
  any(gamma != 0) || (is.list(v) && any(vapply(v, is.matrix, NA)))
}

#' @rdname MRRDM
#' @export
dMRRDM <- function(rt, response, A, b, t0, v, s = 1, st0 = 0, gamma = 0,
                   reset = NULL, silent = FALSE) {
  if (changing(v, gamma)) {
    return(diffusion_race(rt, response, A = A, b = b, t0 = t0, v = v, s = s,
                          st0 = st0, gamma = gamma, reset = reset,
                          silent = silent))
  }
  mr_race(rt, response, pars = list(A = A, b = b, t0 = t0, v = v, s = s),
          drift = "v", pdf = rtdists::dwald, cdf = rtdists::pwald, st0 = st0,
          reset = reset, silent = silent)
}

#' @rdname MRRDM
#' @export
rMRRDM <- function(n, k, A, b, t0, v, s = 1, st0 = 0, gamma = 0,
                   reset = NULL, silent = FALSE) {
  if (changing(v, gamma)) {
    return(r_diffusion_race(n, k, A = A, b = b, t0 = t0, v = v, s = s,
                            st0 = st0, gamma = gamma, reset = reset,
                            silent = silent))
  }
  pars <- race_pars(list(A = A, b = b, t0 = t0, v = v, s = s), drift = "v",
                    nn = n, silent = silent)
  if (any(pars$b < pars$A)) {
    stop("b cannot be smaller than A!", call. = FALSE)
  }
  # the decision time of every accumulator: it starts uniformly in [0, A],
  # or at start, and its finishing time over the rest of the way to b is
  # inverse Gaussian
  draw <- function(start = stats::runif(length(pars$A), 0, pars$A)) {
    distance <- (pars$b - start) / pars$s
    drift <- pars$v / pars$s
    finish <- statmod::rinvgauss(length(distance),
                                 mean = distance / abs(drift),
                                 shape = distance^2)
    # as in rtdists, an accumulator with a negative drift rate never finishes
    finish[drift < 0] <- Inf
    matrix(finish, n)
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
