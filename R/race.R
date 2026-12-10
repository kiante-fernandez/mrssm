# Race level shared by all accumulator families. Parameters are given as in
# rtdists; nn is the number of trials, n_v the number of accumulators.

# The AD type of RTMB. A tape cannot compare parameters, so a comparison is
# made on their values when the tape is recorded (value_of). That is used
# only where the choice is a check of the arguments or changes nothing but
# the numerical accuracy.
is_ad <- function(x) {
  # an AD value is stored as a complex number: the quick test first
  is.complex(x) && inherits(x, "advector")
}

any_ad <- function(...) {
  any(rapply(list(...), is_ad, how = "unlist"))
}

value_of <- function(x) {
  if (!is_ad(x)) {
    return(x)
  }
  # RTMB does not export this; its tests here run on RTMB 1.9 and 2.0
  read <- get0("getValues", asNamespace("RTMB"), inherits = FALSE)
  if (is.null(read)) {
    stop("this version of RTMB is not supported: it has no getValues().",
         call. = FALSE)
  }
  read(x)
}

pnorm <- function(q, log.p = FALSE) {
  if (is_ad(q)) {
    RTMB::pnorm(q, log.p = log.p)
  } else {
    stats::pnorm(q, log.p = log.p)
  }
}

dnorm <- function(x, mean = 0, sd = 1) {
  if (is_ad(x) || is_ad(mean) || is_ad(sd)) {
    RTMB::dnorm(x, mean, sd)
  } else {
    stats::dnorm(x, mean, sd)
  }
}

# A list of single values as a vector; c() loses the AD type if the first
# value is a plain number.
combine <- function(x) {
  if (any_ad(x)) {
    x <- lapply(x, RTMB::advector)
  }
  do.call(c, x)
}

# min() of two values; with a plain number first it does not take an AD one.
lower_of <- function(x, y) {
  min(combine(list(x, y)))
}

# x[...] <- value; assigning an AD value into plain numbers loses its type.
put <- function(x, value, ...) {
  if (is_ad(value) && !is_ad(x)) {
    x <- RTMB::advector(x)
  }
  x[...] <- value
  x
}

# Product over the columns of a matrix; apply() loses the AD type.
row_prod <- function(x) {
  Reduce(`*`, lapply(seq_len(ncol(x)), function(j) x[, j]))
}

# rt and response as trials x selections matrices. end is when a trial
# stopped: its deadline if that cut it short (censored), else its last RT.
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
        any(is.infinite(deadline)) ||
        !length(deadline) %in% c(1, nrow(rt))) {
    stop("deadline needs to be one value, or one value per trial, and ",
         "finite.", call. = FALSE)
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

# One parameter as a trials x accumulators matrix. A parameter given like
# a drift rate is, with k, a list of such matrices, one per selection, if an
# accumulator has a matrix.
par_matrix <- function(arg, varname, dots, nn, n_v, k = NULL) {
  if (!is.list(arg)) {
    if (dots && !is.null(dim(arg))) {
      stop(varname, " cannot be a matrix: give a list with one element per ",
           "accumulator.", call. = FALSE)
    }
    arg <- if (dots) as.list(arg) else list(arg)
  } else if (!dots && length(arg) != n_v) {
    stop("if ", varname, " is a list, its length needs to correspond to ",
         "the number of accumulators.", call. = FALSE)
  }
  per_selection <- dots && !is.null(k) && any(vapply(arg, is.matrix, NA))
  ok <- vapply(arg, function(x) {
    is.numeric(x) && length(x) >= 1 &&
      (per_selection || is.vector(x) || is_ad(x))
  }, NA)
  if (length(arg) < 1 || !all(ok)) {
    stop(varname, " needs to be a numeric vector of length >= 1, ",
         "or a list of such vectors!", call. = FALSE)
  }
  arg <- rep(arg, length.out = n_v)
  if (per_selection) {
    return(selection_list(arg, varname, nn, k))
  }
  do.call(cbind, unname(lapply(arg, rep, length.out = nn)))
}

selection_list <- function(arg, varname, nn, k) {
  # each accumulator's values for a selection
  column <- lapply(seq_along(arg), function(i) {
    x <- arg[[i]]
    if (!is.matrix(x)) {
      x <- rep(x, length.out = nn)
      return(function(selection) x)
    }
    if (!nrow(x) %in% c(1, nn) || !ncol(x) %in% c(1, k)) {
      stop("if ", varname, "[[", i, "]] is a matrix, it needs one row per ",
           "trial and one column per selection.", call. = FALSE)
    }
    rows <- rep_len(seq_len(nrow(x)), nn)
    cols <- rep_len(seq_len(ncol(x)), k)
    function(selection) x[rows, cols[selection]]
  })
  lapply(seq_len(k), function(selection) {
    do.call(cbind, lapply(column, function(f) f(selection)))
  })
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

# pdf and cdf are those of one accumulator, such as rtdists::dwald and pwald.
mr_race <- function(rt, response, pars, drift, pdf, cdf, st0, reset,
                    deadline, silent, per_selection = FALSE) {
  data <- trials(rt, response, deadline)
  nn <- nrow(data$rt)
  pars <- race_pars(pars, drift, nn, silent, ncol(data$rt))
  chosen <- selected(data$response, ncol(pars$b))
  time <- cbind(data$rt, data$end)
  average <- function(density) {
    with_st0(density, time, st0, pars$t0[, 1])
  }
  if (is.null(reset)) {
    if (per_selection || any(vapply(pars, is.list, NA))) {
      stop("per_selection = TRUE and a parameter that changes between ",
           "selections need reset: only then is every selection a race of ",
           "its own.",
           call. = FALSE)
    }
    density <- carry_density(data$response, !chosen, pars, pdf, cdf)
    return(average(density))
  }
  races <- reset_density(data, pars, reset_matrix(reset, pars), pdf, cdf)
  if (!per_selection) {
    return(average(function(rt, i) row_prod(races(rt, i))))
  }
  # only the first race depends on the non-decision time
  out <- races(time, seq_len(nn))
  out <- put(out, average(function(rt, i) races(rt, i, 1)[, 1]),
             seq_len(nn), 1)
  if (!is_ad(out)) {
    out[col(out) > data$made + data$censored] <- NA
  }
  out
}

# The densities below are function(rt, i): trials i at the RTs in rt, whose
# last column is when each trial stopped. With st0 under AD, rt is AD too.

accumulator <- function(f, time, pars, trial, acc, selection = NULL) {
  if (length(trial) == 0) {
    return(numeric(0))
  }
  do.call(f, c(list(time), lapply(pars, function(p) {
    if (is.list(p)) {
      p[[selection]][cbind(trial, acc)]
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
      out <- put(out, out[rows] * accumulator(pdf, rt[rows, j], pars, i[rows],
                                              response[i[rows], j]), rows)
    }
    for (acc in seq_len(ncol(unselected))) {
      rows <- which(unselected[i, acc])
      out <- put(out, out[rows] * (1 - accumulator(cdf, rt[rows, k + 1], pars,
                                                   i[rows], acc)), rows)
    }
    out
  }
}

# Each selection is a new race from reset, timed from the selection before.
# Gives the density of each race, as trials x selections.
reset_density <- function(data, pars, reset, pdf, cdf) {
  response <- data$response
  k <- ncol(response)
  n_v <- ncol(reset)
  later <- pars
  later$A <- pars$A * 0
  later$b <- pars$b - reset
  later$t0 <- pars$t0 * 0
  function(rt, i, races = k) {
    racing <- matrix(TRUE, length(i), n_v)
    out <- matrix(1, length(i), k)
    for (j in seq_len(races)) {
      won <- response[i, j]
      waited <- is.na(won) & data$censored[i] & data$made[i] == j - 1
      p <- if (j == 1) pars else later
      until <- rt[, j]
      until[waited] <- rt[waited, k + 1]
      time <- if (j == 1) until else until - rt[, j - 1]
      first <- which(!is.na(won))
      out <- put(out, accumulator(pdf, time[first], p, i[first], won[first],
                                  j), first, j)
      racing[cbind(first, won[first])] <- FALSE
      for (acc in seq_len(n_v)) {
        rows <- which((!is.na(won) | waited) & racing[, acc])
        out <- put(out, out[rows, j] * (1 - accumulator(cdf, time[rows], p,
                                                        i[rows], acc, j)),
                   rows, j)
      }
    }
    out
  }
}

reset_matrix <- function(reset, pars) {
  reset <- par_matrix(reset, "reset", FALSE, nrow(pars$b), ncol(pars$b))
  if (any(value_of(reset) >= value_of(pars$b))) {
    stop("reset needs to be smaller than b.", call. = FALSE)
  }
  reset
}

# Averages the density over t0 uniform in [t0, t0 + st0]: with integrate(),
# as rtdists does, or under AD with a rule that can be recorded.
with_st0 <- function(density, rt, st0, t0) {
  nn <- nrow(rt)
  check_st0(st0)
  st0 <- rep(st0, length.out = nn)
  # a parameter is never taken as 0: its value changes after the recording
  fixed <- !is_ad(st0) & value_of(st0) == 0
  if (all(fixed)) {
    return(density(rt, seq_len(nn)))
  }
  out <- numeric(nn)
  if (any(fixed)) {
    out <- put(out, density(rt[fixed, , drop = FALSE], which(fixed)), fixed)
  }
  todo <- which(!fixed)
  # integrate() takes plain numbers only
  taped <- any_ad(st0, t0, density(rt[todo, , drop = FALSE], todo))
  average <- if (taped) st0_rule else st0_integral
  for (i in todo) {
    out <- put(out, average(density, rt, st0[i], t0[i], i), i)
  }
  out
}

st0_integral <- function(density, rt, st0, t0, i) {
  earlier <- function(u) {
    rows <- rep(i, length(u))
    density(pmax(rt[rows, , drop = FALSE] - u, 0), rows)
  }
  stats::integrate(earlier, 0, st0)$value / st0
}

# The average for trial i by a Gauss-Legendre rule over the share of
# [0, st0] in which its first event is possible. Beyond it the density is
# 0, or 1 for a trial without a selection (nothing can have finished).
ST0_NODES <- 30
st0_rule <- function(density, rt, st0, t0, i) {
  none <- is.na(rt[i, 1])
  first <- if (none) rt[i, ncol(rt)] else rt[i, 1]
  share <- max(lower_of(1, (first - t0) / st0), 0)
  q <- legendre(ST0_NODES)
  rows <- rep(i, ST0_NODES)
  earlier <- rt[rows, , drop = FALSE] - share * st0 * q$nodes
  share * sum(q$weights * density(earlier, rows)) + none * (1 - share)
}

race_frame <- function(rt, response, st0) {
  check_st0(st0)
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

# k selections for races that change after a selection. draw() gives each
# accumulator's time since the selection before.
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
  if (!(is.vector(t0, "numeric") || is_ad(t0)) || length(t0) < 1) {
    stop("t0 needs to be one value, or one value per trial.", call. = FALSE)
  }
}

check_st0 <- function(st0) {
  if (!is.numeric(st0) || anyNA(value_of(st0)) || any(value_of(st0) < 0)) {
    stop("st0 needs to be a numeric vector with values >= 0.", call. = FALSE)
  }
}

check_k <- function(k, n_v) {
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 1 || k > n_v ||
        k != round(k)) {
    stop("k needs to be a single number from 1 to the number of ",
         "accumulators.", call. = FALSE)
  }
}
