# Race level shared by all accumulator families (internal). Parameters are
# given as in rtdists; nn is the number of trials, n_v of accumulators.

# rt and response as trials x selections matrices; a data frame holds both.
# A selection that was not made is NA. A trial with a deadline that made
# fewer selections than there are columns is censored: it stopped at the
# deadline (end), not at its last RT.
trials <- function(rt, response, deadline = NA) {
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
  made <- !is.na(rt)
  if (any(made != !is.na(response)) ||
        any(made[, -1] & !made[, -ncol(rt)])) {
    stop("a selection that was not made needs to be NA in rt and in ",
         "response, and so do the selections after it.", call. = FALSE)
  }
  n <- rowSums(made)
  last <- numeric(nrow(rt))
  last[n > 0] <- rt[cbind(which(n > 0), n[n > 0])]
  if (!(is.numeric(deadline) || all(is.na(deadline))) ||
        !length(deadline) %in% c(1, nrow(rt))) {
    stop("deadline needs to be one value, or one value per trial.",
         call. = FALSE)
  }
  deadline <- rep(deadline, length.out = nrow(rt))
  if (any(deadline < last, na.rm = TRUE)) {
    stop("deadline cannot be before an RT of its trial.", call. = FALSE)
  }
  censored <- n < ncol(rt) & !is.na(deadline) & deadline > last
  if (any(n == 0 & !censored)) {
    stop("a trial without a selection needs a deadline.", call. = FALSE)
  }
  list(rt = rt, response = response, made = n, censored = censored,
       end = ifelse(censored, deadline, last))
}

# One parameter as a trials x accumulators matrix. With k, an element of a
# list can be a trials x selections matrix, and the parameter is then a
# trials x accumulators x selections array.
par_matrix <- function(arg, varname, dots, nn, n_v, k = NULL) {
  if (!is.list(arg)) {
    arg <- if (dots) as.list(arg) else list(arg)
  } else if (!dots && length(arg) != n_v) {
    stop("if ", varname, " is a list, its length needs to correspond to ",
         "the number of accumulators.", call. = FALSE)
  }
  per_selection <- !is.null(k) && any(vapply(arg, is.matrix, NA))
  ok <- vapply(arg, function(x) {
    is.numeric(x) && length(x) >= 1 && (per_selection || is.vector(x))
  }, NA)
  if (length(arg) < 1 || !all(ok)) {
    stop(varname, " needs to be a numeric vector of length >= 1, ",
         "or a list of such vectors!", call. = FALSE)
  }
  arg <- rep(arg, length.out = n_v)
  if (per_selection) {
    return(selection_array(arg, varname, nn, k))
  }
  matrix(vapply(arg, rep, numeric(nn), length.out = nn), nn, n_v)
}

# A list with one vector or trials x selections matrix per accumulator, as a
# trials x accumulators x selections array.
selection_array <- function(arg, varname, nn, k) {
  out <- array(dim = c(nn, length(arg), k))
  for (i in seq_along(arg)) {
    x <- arg[[i]]
    if (!is.numeric(x) || length(x) < 1) {
      stop(varname, "[[", i, "]] needs to be a numeric vector or matrix!",
           call. = FALSE)
    }
    if (is.matrix(x)) {
      if (!nrow(x) %in% c(1, nn) || !ncol(x) %in% c(1, k)) {
        stop("if ", varname, "[[", i, "]] is a matrix, it needs one row per ",
             "trial and one column per selection.", call. = FALSE)
      }
      x <- x[rep_len(seq_len(nrow(x)), nn), rep_len(seq_len(ncol(x)), k)]
    }
    out[, i, ] <- matrix(rep(x, length.out = nn * k), nn, k)
  }
  out
}

race_pars <- function(pars, drift, nn, silent, k = NULL) {
  check_t0(pars$t0)
  n_v <- max(lengths(pars[drift]))
  if (!silent) {
    message("Results based on ", n_v, " accumulators/drift rates.")
  }
  Map(par_matrix, pars, names(pars), names(pars) %in% drift,
      MoreArgs = list(nn = nn, n_v = n_v, k = k))
}

# Validates response and returns which accumulators each trial selects.
selected <- function(response, n_v) {
  if (n_v < 2) {
    stop("There need to be at least two accumulators/drift rates.",
         call. = FALSE)
  }
  made <- !is.na(response)
  if (any(made) && (!is.numeric(response) ||
                      any(response[made] != round(response[made])) ||
                      max(response[made]) > n_v)) {
    stop("response needs to be numeric with integers up to number of ",
         "accumulators.", call. = FALSE)
  }
  if (any(response[made] < 1)) {
    stop("the first response/accumulator must have value 1.", call. = FALSE)
  }
  out <- matrix(FALSE, nrow(response), n_v)
  out[cbind(row(response)[made], response[made])] <- TRUE
  if (any(rowSums(out) != rowSums(made))) {
    stop("an accumulator can be selected only once in a trial.",
         call. = FALSE)
  }
  out
}

# Density of each trial. pdf and cdf are those of one accumulator, such as
# rtdists::dwald and pwald. With each, the density of each selection.
mr_race <- function(rt, response, pars, drift, pdf, cdf, st0, reset,
                    deadline, silent, each = FALSE) {
  data <- trials(rt, response, deadline)
  nn <- nrow(data$rt)
  pars <- race_pars(pars, drift, nn, silent, ncol(data$rt))
  chosen <- selected(data$response, ncol(pars$b))
  time <- cbind(data$rt, data$end)
  if (is.null(reset)) {
    if (each || any(lengths(lapply(pars, dim)) == 3)) {
      stop("each = TRUE and a parameter that changes between selections ",
           "need reset: only then is every selection a race of its own.",
           call. = FALSE)
    }
    density <- carry_density(data$response, !chosen, pars, pdf, cdf)
    return(with_st0(density, time, st0))
  }
  races <- reset_density(data, pars, reset_matrix(reset, pars), pdf, cdf)
  if (!each) {
    return(with_st0(function(rt, i) apply(races(rt, i), 1, prod), time, st0))
  }
  # only the first race depends on the non-decision time
  out <- races(time, seq_len(nn))
  out[, 1] <- with_st0(function(rt, i) races(rt, i, 1)[, 1], time, st0)
  out[col(out) > data$made + data$censored] <- NA
  out
}

# The densities below are function(rt, i): trials i at the RTs in rt, whose
# last column is when each trial stopped.

# One accumulator function for the trials in rows, at their accumulators acc.
accumulator <- function(f, time, pars, trial, acc, selection = NULL) {
  if (length(trial) == 0) {
    return(numeric(0))
  }
  do.call(f, c(list(time), lapply(pars, function(p) {
    if (length(dim(p)) == 3) {
      p[cbind(trial, acc, selection)]
    } else {
      p[cbind(trial, acc)]
    }
  })))
}

# The unselected accumulators have not finished when the trial stops.
carry_density <- function(response, unselected, pars, pdf, cdf) {
  k <- ncol(response)
  function(rt, i) {
    out <- rep(1, length(i))
    for (j in seq_len(k)) {
      rows <- which(!is.na(response[i, j]))
      out[rows] <- out[rows] * accumulator(pdf, rt[rows, j], pars, i[rows],
                                           response[i[rows], j])
    }
    for (acc in seq_len(ncol(unselected))) {
      rows <- which(unselected[i, acc])
      out[rows] <- out[rows] *
        (1 - accumulator(cdf, rt[rows, k + 1], pars, i[rows], acc))
    }
    out
  }
}

# Each selection is a new race from reset, timed from the selection before:
# function(rt, i, races) gives the density of each of the first `races`
# races, as trials x selections (1 for a race a trial does not have). A
# censored trial has a last race without a winner. A parameter with a third
# dimension has one slice per selection.
reset_density <- function(data, pars, reset, pdf, cdf) {
  response <- data$response
  k <- ncol(response)
  n_v <- ncol(reset)
  later <- pars
  later$A <- pars$A * 0
  later$b <- pars$b - as.vector(reset)
  later$t0 <- pars$t0 * 0
  function(rt, i, races = k) {
    racing <- matrix(TRUE, length(i), n_v)
    out <- matrix(1, length(i), k)
    for (j in seq_len(races)) {
      won <- response[i, j]
      waited <- is.na(won) & data$censored[i] & data$made[i] == j - 1
      p <- if (j == 1) pars else later
      until <- ifelse(waited, rt[, k + 1], rt[, j])
      time <- if (j == 1) until else until - rt[, j - 1]
      first <- which(!is.na(won))
      out[first, j] <- accumulator(pdf, time[first], p, i[first], won[first],
                                   j)
      racing[cbind(first, won[first])] <- FALSE
      for (acc in seq_len(n_v)) {
        rows <- which((!is.na(won) | waited) & racing[, acc])
        out[rows, j] <- out[rows, j] *
          (1 - accumulator(cdf, time[rows], p, i[rows], acc, j))
      }
    }
    out
  }
}

reset_matrix <- function(reset, pars) {
  reset <- par_matrix(reset, "reset", FALSE, nrow(pars$b), ncol(pars$b))
  if (any(as.vector(reset) >= pars$b)) {
    stop("reset needs to be smaller than b.", call. = FALSE)
  }
  reset
}

# Averages the density over t0 uniform in [t0, t0 + st0], as rtdists does.
with_st0 <- function(density, rt, st0) {
  nn <- nrow(rt)
  if (!is.numeric(st0) || anyNA(st0) || any(st0 < 0)) {
    stop("st0 needs to be a numeric vector with values >= 0.", call. = FALSE)
  }
  st0 <- rep(st0, length.out = nn)
  fixed <- st0 == 0
  out <- numeric(nn)
  if (any(fixed)) {
    out[fixed] <- density(rt[fixed, , drop = FALSE], which(fixed))
  }
  for (i in which(!fixed)) {
    earlier <- function(u) {
      rows <- rep(i, length(u))
      density(pmax(rt[rows, , drop = FALSE] - u, 0), rows)
    }
    out[i] <- stats::integrate(earlier, 0, st0[i])$value / st0[i]
  }
  out
}

# The data frame the r functions return.
race_frame <- function(rt, response, st0) {
  k <- ncol(rt)
  rt <- rt + stats::runif(nrow(rt), 0, rep(st0, length.out = nrow(rt)))
  out <- data.frame(rt, response)
  names(out) <- c(paste0("rt_", seq_len(k)), paste0("response_", seq_len(k)))
  out
}

# The first k finishers; a selection that never happens is NA.
first_k <- function(rt, k, st0) {
  nn <- nrow(rt)
  n_v <- ncol(rt)
  check_k(k, n_v)
  finishing_order <- t(matrix(apply(rt, 1, order), n_v, nn))
  response <- finishing_order[, seq_len(k), drop = FALSE]
  rt <- matrix(rt[cbind(rep(seq_len(nn), k), as.vector(response))], nn, k)
  never <- !is.finite(rt)
  rt[never] <- NA
  response[never] <- NA
  race_frame(rt, response, st0)
}

# k selections for races that change after a selection: draw(i, racing,
# response, rt) gives each accumulator's time since the selection before,
# from the selections made so far.
select_k <- function(n, k, n_v, draw, after = NULL) {
  check_k(k, n_v)
  trial <- seq_len(n)
  racing <- matrix(TRUE, n, n_v)
  clock <- numeric(n)
  rt <- matrix(NA_real_, n, k)
  response <- matrix(NA_integer_, n, k)
  for (i in seq_len(k)) {
    finish <- draw(i, racing, response, rt)
    finish[!racing] <- Inf
    first <- apply(finish, 1, which.min)
    gap <- finish[cbind(trial, first)]
    clock <- clock + gap
    done <- is.finite(clock)
    rt[done, i] <- clock[done]
    response[done, i] <- first[done]
    racing[cbind(trial, first)] <- FALSE
    racing[!done, ] <- FALSE
    if (i < k && !is.null(after)) {
      after(i, racing, gap)
    }
  }
  list(rt = rt, response = response)
}

# draw(start) gives every accumulator's decision time from start.
race_sim <- function(n, k, pars, draw, st0, reset) {
  if (any(pars$b < pars$A)) {
    stop("b cannot be smaller than A!", call. = FALSE)
  }
  if (is.null(reset)) {
    return(first_k(draw() + pars$t0, k, st0))
  }
  reset <- reset_matrix(reset, pars)
  sim <- select_k(n, k, ncol(reset), function(i, ...) {
    if (i == 1) draw() else draw(reset)
  })
  race_frame(sim$rt + pars$t0[, 1], sim$response, st0)
}

check_t0 <- function(t0) {
  if (!is.vector(t0, "numeric") || length(t0) < 1) {
    stop("t0 needs to be one value, or one value per trial.", call. = FALSE)
  }
}

check_k <- function(k, n_v) {
  if (length(k) != 1 || k < 1 || k > n_v) {
    stop("k needs to be a single number from 1 to the number of ",
         "accumulators.", call. = FALSE)
  }
}
