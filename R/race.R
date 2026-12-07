# Race level shared by all accumulator families (internal). Parameters are
# given as in rtdists; nn is the number of trials, n_v of accumulators.

# rt and response as trials x selections matrices; a data frame holds both.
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

race_pars <- function(pars, drift, nn, silent) {
  check_t0(pars$t0)
  n_v <- max(lengths(pars[drift]))
  if (!silent) {
    message("Results based on ", n_v, " accumulators/drift rates.")
  }
  Map(par_matrix, pars, names(pars), names(pars) %in% drift,
      MoreArgs = list(nn = nn, n_v = n_v))
}

# Validates response and returns which accumulators each trial selects.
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

# Density of each trial. pdf and cdf are those of one accumulator, such as
# rtdists::dwald and pwald.
mr_race <- function(rt, response, pars, drift, pdf, cdf, st0 = 0,
                    reset = NULL, silent = FALSE) {
  data <- trials(rt, response)
  nn <- nrow(data$rt)
  pars <- race_pars(pars, drift, nn, silent)
  chosen <- selected(data$response, ncol(pars[[1]]))
  density <- if (is.null(reset)) {
    carry_density(data$response, !chosen, pars, pdf, cdf)
  } else {
    reset_density(data$response, pars, reset_matrix(reset, pars), pdf, cdf)
  }
  with_st0(density, data$rt, st0)
}

# The two densities below are function(rt, i): trials i at the RTs in rt.

# The unselected accumulators have not finished by the last RT.
carry_density <- function(response, unselected, pars, pdf, cdf) {
  k <- ncol(response)
  n_v <- ncol(unselected)
  # the unselected accumulators of each trial
  rest <- matrix(t(col(unselected))[t(unselected)], nrow(response), n_v - k,
                 byrow = TRUE)
  function(rt, i) {
    term <- function(f, rt, acc) {
      do.call(f, c(list(rt), lapply(pars, function(p) p[cbind(i, acc)])))
    }
    out <- 1
    for (j in seq_len(k)) {
      out <- out * term(pdf, rt[, j], response[i, j])
    }
    for (j in seq_len(n_v - k)) {
      out <- out * (1 - term(cdf, rt[, k], rest[i, j]))
    }
    out
  }
}

# Each selection is a new race from reset, timed from the selection before.
# A parameter with a third dimension has one slice per selection.
reset_density <- function(response, pars, reset, pdf, cdf) {
  k <- ncol(response)
  n_v <- ncol(reset)
  later <- pars
  later$A <- pars$A * 0
  later$b <- pars$b - reset
  later$t0 <- pars$t0 * 0
  function(rt, i) {
    row <- seq_along(i)
    racing <- matrix(TRUE, length(i), n_v)
    out <- 1
    for (j in seq_len(k)) {
      p <- if (j == 1) pars else later
      time <- if (j == 1) rt[, 1] else rt[, j] - rt[, j - 1]
      term <- function(f, acc) {
        do.call(f, c(list(time), lapply(p, function(x) {
          if (length(dim(x)) == 3) x[cbind(i, acc, j)] else x[cbind(i, acc)]
        })))
      }
      out <- out * term(pdf, response[i, j])
      racing[cbind(row, response[i, j])] <- FALSE
      for (acc in seq_len(n_v)) {
        out <- out * ifelse(racing[, acc], 1 - term(cdf, acc), 1)
      }
    }
    out
  }
}

reset_matrix <- function(reset, pars) {
  reset <- par_matrix(reset, "reset", FALSE, nrow(pars$b), ncol(pars$b))
  if (any(reset >= pars$b)) {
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
race_frame <- function(rt, response, st0 = 0) {
  k <- ncol(rt)
  rt <- rt + stats::runif(nrow(rt), 0, rep(st0, length.out = nrow(rt)))
  out <- data.frame(rt, response)
  names(out) <- c(paste0("rt_", seq_len(k)), paste0("response_", seq_len(k)))
  out
}

# The first k finishers; a selection that never happens is NA.
first_k <- function(rt, k, st0 = 0) {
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

# k selections for races that change after a selection: draw(i, racing) gives
# each accumulator's time since the selection before.
select_k <- function(n, k, n_v, draw, after = NULL) {
  check_k(k, n_v)
  trial <- seq_len(n)
  racing <- matrix(TRUE, n, n_v)
  clock <- numeric(n)
  rt <- matrix(NA_real_, n, k)
  response <- matrix(NA_integer_, n, k)
  for (i in seq_len(k)) {
    finish <- draw(i, racing)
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
  sim <- select_k(n, k, ncol(reset), function(i, racing) {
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
