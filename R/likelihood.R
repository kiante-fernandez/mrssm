#' Generic log-likelihood function for sequential sampling models
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under a specified sequential sampling model with given parameters. This function
#' is designed for use with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param density_func The density function to use (e.g., dSCOIA, dSCODA, etc.)
#' @param param_names Character vector with parameter names to extract from pars
#' @param fixed_params List of parameters that are fixed (not optimized)
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @importFrom stats approx density bw.SJ bw.nrd0 dnorm
#' @importFrom parallel detectCores makeCluster stopCluster
#' @importFrom doParallel registerDoParallel
#' @importFrom foreach foreach %dopar%
#'
#' @keywords internal
ll_sequential_model <- function(pars, rt, choices, item_values,
                                density_func,
                                param_names = c("v", "threshold", "t0"),
                                fixed_params = list(s = 1),
                                dt = 0.001, n_sim = 1000, temperature = 0.2,
                                parallel = FALSE, cores = NULL) {

  # Extract parameters from pars based on param_names
  model_params <- as.list(pars[param_names])

  # Add fixed parameters
  model_params <- c(model_params, fixed_params)

  # Input validation
  if (any(is.na(pars)) ||
      (("v" %in% param_names) && pars["v"] <= 0) ||
      (("threshold" %in% param_names) && pars["threshold"] <= 0) ||
      (("t0" %in% param_names) && pars["t0"] < 0) ||
      (("tau" %in% param_names) && pars["tau"] <= 0)) {
    return(1e6)  # Return large value if invalid parameters
  }

  # Determine number of trials
  if (is.data.frame(rt)) {
    n_trials <- nrow(rt)
  } else if (is.list(rt)) {
    n_trials <- length(rt)
  } else {
    n_trials <- 1
    rt <- list(rt)
    choices <- list(choices)
    if (!is.list(item_values)) {
      item_values <- list(item_values)
    }
  }

  # Convert item_values to list format if it's a matrix
  if (is.matrix(item_values) || is.data.frame(item_values)) {
    item_values_list <- lapply(1:nrow(item_values), function(i) item_values[i, ])
  } else if (is.list(item_values)) {
    item_values_list <- item_values
  } else {
    # If single vector, replicate for all trials
    item_values_list <- replicate(n_trials, item_values, simplify = FALSE)
  }

  # Add common parameters
  model_params$dt <- dt
  model_params$n_sim <- n_sim
  model_params$temperature <- temperature
  model_params$log <- TRUE

  # Set up for parallel processing if requested
  if (parallel) {
    if (is.null(cores)) {
      cores <- parallel::detectCores() - 1
      if (cores < 1) cores <- 1
    }

    cl <- parallel::makeCluster(cores)
    doParallel::registerDoParallel(cl)

    # Parallel processing for multiple trials
    log_lik <- tryCatch({
      results <- foreach::foreach(i = 1:n_trials, .combine = sum,
                                  .export = c(deparse(substitute(density_func)))) %dopar% {
                                    # Extract data for this trial
                                    if (is.data.frame(rt)) {
                                      rt_i <- as.numeric(rt[i, ])
                                      choices_i <- as.numeric(choices[i, ])
                                    } else {
                                      rt_i <- rt[[i]]
                                      choices_i <- choices[[i]]
                                    }

                                    # Create call parameters for this trial
                                    trial_params <- c(
                                      list(
                                        rt = rt_i,
                                        choice = choices_i,
                                        item_values = item_values_list[[i]]
                                      ),
                                      model_params
                                    )

                                    # Calculate log-density for this trial
                                    log_dens <- do.call(density_func, trial_params)

                                    if (is.infinite(log_dens) || is.na(log_dens)) {
                                      return(-1e6 / n_trials)  # Penalize but avoid -Inf
                                    }
                                    return(log_dens)
                                  }

      parallel::stopCluster(cl)
      return(-results)  # Return negative for minimization

    }, error = function(e) {
      parallel::stopCluster(cl)
      warning("Error in parallel processing: ", e$message)
      return(1e6)
    })

  } else {
    # Sequential processing
    log_lik <- 0

    for (i in 1:n_trials) {
      # Extract data for this trial
      if (is.data.frame(rt)) {
        rt_i <- as.numeric(rt[i, ])
        choices_i <- as.numeric(choices[i, ])
      } else {
        rt_i <- rt[[i]]
        choices_i <- choices[[i]]
      }

      # Create call parameters for this trial
      trial_params <- c(
        list(
          rt = rt_i,
          choice = choices_i,
          item_values = item_values_list[[i]]
        ),
        model_params
      )

      # Calculate log-density for this trial
      log_dens <- do.call(density_func, trial_params)

      if (is.infinite(log_dens) || is.na(log_dens)) {
        log_lik <- log_lik - 1e6 / n_trials  # Penalize but avoid -Inf
      } else {
        log_lik <- log_lik + log_dens
      }
    }

    return(-log_lik)  # Return negative for minimization
  }
}

#' Log-likelihood function for SCOIA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the SCOIA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), and t0 (non-decision time)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_SCOIA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dSCOIA,
    param_names = c("v", "threshold", "t0"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for SCODA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the SCODA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), t0 (non-decision time), and tau (temperature parameter)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_SCODA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dSCODA,
    param_names = c("v", "threshold", "t0", "tau"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for SSOIA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the SSOIA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), and t0 (non-decision time)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_SSOIA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dSSOIA,
    param_names = c("v", "threshold", "t0"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for SSODA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the SSODA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), t0 (non-decision time), and tau (temperature parameter)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_SSODA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dSSODA,
    param_names = c("v", "threshold", "t0", "tau"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for PCOIA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the PCOIA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), and t0 (non-decision time)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_PCOIA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dPCOIA,
    param_names = c("v", "threshold", "t0"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for PCODA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the PCODA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), t0 (non-decision time), and tau (temperature parameter)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_PCODA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dPCODA,
    param_names = c("v", "threshold", "t0", "tau"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for PSOIA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the PSOIA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), and t0 (non-decision time)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_PSOIA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dPSOIA,
    param_names = c("v", "threshold", "t0"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}

#' Log-likelihood function for PSODA model
#'
#' @description
#' Calculates the log-likelihood of a set of observed choices and reaction times
#' under the PSODA model with given parameters. This function is designed for use
#' with optimization functions like nlminb or optim for parameter recovery.
#'
#' @param pars Named vector of parameters to estimate: v (drift rate scaling),
#'        threshold (evidence threshold), t0 (non-decision time), and tau (temperature parameter)
#' @param rt Data frame of reaction times, where each row contains a trial's reaction times
#' @param choices Data frame of observed choices (0-indexed), where each row contains a trial's choices
#' @param item_values Matrix where each row contains the item values for one trial
#' @param dt Time step (default: 0.001)
#' @param n_sim Number of simulations per trial (default: 1000)
#' @param temperature Temperature parameter for soft matching (default: 0.2)
#' @param parallel Logical indicating whether to use parallel processing (default: FALSE)
#' @param cores Number of cores to use if parallel is TRUE (default: NULL, which uses detectCores() - 1)
#'
#' @return Negative log-likelihood
#'
#' @export
ll_PSODA <- function(pars, rt, choices, item_values,
                     dt = 0.001, n_sim = 1000, temperature = 0.2,
                     parallel = FALSE, cores = NULL) {
  ll_sequential_model(
    pars = pars,
    rt = rt,
    choices = choices,
    item_values = item_values,
    density_func = dPSODA,
    param_names = c("v", "threshold", "t0", "tau"),
    fixed_params = list(s = 1),
    dt = dt,
    n_sim = n_sim,
    temperature = temperature,
    parallel = parallel,
    cores = cores
  )
}
