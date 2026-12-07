# Race level of the multi-response models, shared by every accumulator
# family. Nothing here is exported. mr_race() is the race equation of rtdists
# (n1PDF) for k selections, and the arguments follow rtdists:
#   - drift parameters (v for the racing diffusion model): a vector with one
#     value per accumulator, or a list with one vector per accumulator when
#     the values differ between trials;
#   - the other parameters (A, b, t0, s): a vector of trialwise values that
#     all accumulators share, or a list with one such vector per accumulator.
# As in rtdists, nn is the number of trials and n_v the number of
# accumulators.

# rt and response as trials x selections matrices. A data frame with columns
# rt_1.. and response_1.. (what the r functions return), or rt and response
# (what rtdists returns), holds both.
trials <- function(rt, response) {
  if (is.data.frame(rt)) {
    response <- rt[grep("^response(_[0-9]+)?$", names(rt))]
    rt <- rt[grep("^rt(_[0-9]+)?$", names(rt))]
  }
  rt <- unname(as.matrix(rt))
  response <- unname(as.matrix(response))
  if (!identical(dim(rt), dim(response))) {
    stop("rt and response need to have the same dimensions.", call. = FALSE)
  }
  if (ncol(rt) > 1 && any(rt[, -1] < rt[, -ncol(rt)], na.rm = TRUE)) {
    stop("rt cannot decrease from one selection to the next.", call. = FALSE)
  }
  list(rt = rt, response = response)
}

# One parameter as a trials x accumulators matrix.
par_matrix <- function(arg, varname, dots, nn, n_v) {
  if (!is.list(arg)) {
    arg <- if (dots) as.list(arg) else list(arg)
  } else if (!dots && length(arg) != n_v) {
    stop("if ", varname, " is a list, its length needs to correspond to ",
         "the number of accumulators.", call. = FALSE)
  }
  ok <- vapply(arg, function(x) is.vector(x, "numeric") && length(x) >= 1, NA)
  if (length(arg) < 1 || !all(ok)) {
    stop(varname, " needs to be a numeric vector of length >= 1, ",
         "or a list of such vectors!", call. = FALSE)
  }
  arg <- rep(arg, length.out = n_v)
  matrix(vapply(arg, rep, numeric(nn), length.out = nn), nn, n_v)
}

# All parameters as trials x accumulators matrices. The number of
# accumulators is the number of drift rates, as in rtdists.
race_pars <- function(pars, drift, nn, silent) {
  n_v <- max(lengths(pars[drift]))
  if (!silent) {
    message("Results based on ", n_v, " accumulators/drift rates.")
  }
  Map(par_matrix, pars, names(pars), names(pars) %in% drift,
      MoreArgs = list(nn = nn, n_v = n_v))
}

# Checks response against the number of accumulators and returns which
# accumulators each trial selects (trials x accumulators, logical).
selected <- function(response, n_v) {
  if (n_v < 2) {
    stop("There need to be at least two accumulators/drift rates.",
         call. = FALSE)
  }
  if (!is.numeric(response) || anyNA(response) ||
        any(response != round(response)) || max(response) > n_v) {
    stop("response needs to be numeric with integers up to number of ",
         "accumulators.", call. = FALSE)
  }
  if (any(response < 1)) {
    stop("the first response/accumulator must have value 1.", call. = FALSE)
  }
  out <- matrix(FALSE, nrow(response), n_v)
  out[cbind(rep(seq_len(nrow(response)), ncol(response)),
            as.vector(response))] <- TRUE
  if (any(rowSums(out) != ncol(response))) {
    stop("an accumulator can be selected only once in a trial.",
         call. = FALSE)
  }
  out
}

# Density of each trial of a race between independent accumulators that a
# selection leaves unchanged: the selected accumulators finish at their RTs
# and the others have not finished by the last one. With one selection this
# is rtdists::n1PDF.
#   pars:     named list of the parameters as the user gave them, in the
#             order pdf and cdf take them
#   drift:    names of the drift parameters
#   pdf, cdf: density and distribution function of one accumulator,
#             function(rt, <pars>), such as rtdists::dwald and pwald
mr_race <- function(rt, response, pars, drift, pdf, cdf, silent = FALSE) {
  data <- trials(rt, response)
  rt <- data$rt
  response <- data$response
  nn <- nrow(rt)
  k <- ncol(rt)
  pars <- race_pars(pars, drift, nn, silent)
  n_v <- ncol(pars[[1]])
  unselected <- !selected(response, n_v)
  # the unselected accumulators of each trial, one row per trial
  rest <- matrix(t(col(unselected))[t(unselected)], nn, n_v - k, byrow = TRUE)

  # f at the given RTs, with the parameters of accumulator acc[i] in trial i
  trial <- seq_len(nn)
  term <- function(f, rt, acc) {
    do.call(f, c(list(rt), lapply(pars, function(p) p[cbind(trial, acc)])))
  }
  out <- 1
  for (i in seq_len(k)) {
    out <- out * term(pdf, rt[, i], response[, i])
  }
  for (i in seq_len(n_v - k)) {
    out <- out * (1 - term(cdf, rt[, k], rest[, i]))
  }
  out
}

# The data frame the r functions return: rt_1..rt_k and response_1..response_k.
race_frame <- function(rt, response) {
  k <- ncol(rt)
  out <- data.frame(rt, response)
  names(out) <- c(paste0("rt_", seq_len(k)), paste0("response_", seq_len(k)))
  out
}

# The first k finishers of each trial. rt holds the response time of every
# accumulator (trials x accumulators). A selection that never happens
# (infinite time) is NA.
first_k <- function(rt, k) {
  nn <- nrow(rt)
  n_v <- ncol(rt)
  check_k(k, n_v)
  finishing_order <- t(matrix(apply(rt, 1, order), n_v, nn))
  response <- finishing_order[, seq_len(k), drop = FALSE]
  rt <- matrix(rt[cbind(rep(seq_len(nn), k), as.vector(response))], nn, k)
  never <- !is.finite(rt)
  rt[never] <- NA
  response[never] <- NA
  race_frame(rt, response)
}

check_k <- function(k, n_v) {
  if (length(k) != 1 || k < 1 || k > n_v) {
    stop("k needs to be a single number from 1 to the number of ",
         "accumulators.", call. = FALSE)
  }
}
