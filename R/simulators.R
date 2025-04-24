# Internal sigmoid function for model calculations
#
# @param x Numeric input value
# @param tau Temperature parameter (default: 10)
# @return Value between 0 and 1
# @keywords internal
sigmoid <- function(x, tau = 10) {
  1 / (1 + exp(-tau * x))
}

#' Sequential Carry Over with Independent Accumulation (SCOIA)
#'
#' @description
#' Simulates a sequential choice process where evidence for each item
#' accumulates independently over time until a threshold is reached.
#' The model selects k items sequentially from a set of n items.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times, applied once after all selections (default: 0.2)
#' @param s Noise parameter for evidence accumulation (default: 1.0)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rSCOIA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rSCOIA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rSCOIA(3)
#'
#' @export
rSCOIA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1, t0 = 0.2, s = 1.0, dt = 0.001, max_time = 1000) {
  # Call the C++ implementation
  return(rSCOIA_cpp(n = n,
                    item_values = item_values,
                    k = k,
                    v = v,
                    threshold = threshold,
                    t0 = t0,
                    s = s,
                    dt = dt,
                    max_time = max_time,
                    batch_size = 100))  # Using a default batch size of 10
}

#' Sequential Carry Over with Dependent Accumulation (SCODA)
#'
#' @description
#' Simulates a sequential choice process where evidence for each item
#' accumulates with dependency on other items' values. The model selects k items
#' sequentially from a set of n items.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times (default: 0.2)
#' @param tau Temperature parameter for sigmoid transformation (default: 10)
#' @param s Noise parameter for evidence accumulation (default: 1.0)
#' @param dt Time step for simulation (default: 0.01)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rSCODA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rSCODA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rSCODA(3)
#'
#' @export
rSCODA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, tau = 10, s = 1.0, dt = 0.001, max_time = 1000) {
  # Call the C++ implementation
  return(rSCODA_cpp(n = n,
                    item_values = item_values,
                    k = k,
                    v = v,
                    threshold = threshold,
                    t0 = t0,
                    tau = tau,
                    s = s,
                    dt = dt,
                    max_time = max_time,
                    batch_size = 100))
}

#' Sequential Start Over with Independent Accumulation (SSOIA)
#'
#' @description
#' Simulates a sequential choice process where evidence for each item
#' accumulates independently over time until a threshold is reached.
#' The model selects k items sequentially from a set of n items, with
#' evidence accumulation restarting for each selection.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times, applied once after all selections (default: 0.2)
#' @param s Noise parameter for evidence accumulation (default: 1.0)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rSSOIA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rSSOIA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rSSOIA(3)
#'
#' @export
rSSOIA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, s = 1.0, dt = 0.001, max_time = 1000) {
  # Call the C++ implementation
  return(rSSOIA_cpp(n = n,
                    item_values = item_values,
                    k = k,
                    v = v,
                    threshold = threshold,
                    t0 = t0,
                    s = s,
                    dt = dt,
                    max_time = max_time,
                    batch_size = 100))
  # # Validate n
  # if(!is.numeric(n) || n < 1 || n != round(n)) {
  #   stop("n must be a positive integer")
  # }
  #
  # # Process item_values based on what's provided
  # if (is.null(item_values)) {
  #   # Generate random values for each trial
  #   n_items_per_trial <- 4  # Default number of items
  #   all_item_values <- matrix(runif(n * n_items_per_trial, min = 0.01, max = 1.0),
  #                             nrow = n, ncol = n_items_per_trial)
  #   warning("Item values not provided. Generated random values for each trial.")
  # } else if (is.vector(item_values)) {
  #   # Same item values for all trials
  #   n_items_per_trial <- length(item_values)
  #   all_item_values <- matrix(rep(item_values, n), nrow = n, byrow = TRUE)
  # } else if (is.matrix(item_values) || is.data.frame(item_values)) {
  #   # Matrix/data.frame with different values for each trial
  #   if (nrow(item_values) != n) {
  #     stop(paste0("Number of rows in item_values (", nrow(item_values),
  #                 ") must match number of trials (", n, ")"))
  #   }
  #   all_item_values <- as.matrix(item_values)
  #   n_items_per_trial <- ncol(all_item_values)
  # } else {
  #   stop("item_values must be NULL, a vector, a matrix, or a data frame")
  # }
  #
  # # Check if there are enough items to select k
  # if (k > n_items_per_trial) {
  #   stop(paste0("Cannot select ", k, " items from a set of ", n_items_per_trial, " items."))
  # }
  #
  # # Pre-allocate results data frame
  # col_names <- c(
  #   paste0("choice_", 1:k),
  #   paste0("rt_", 1:k),
  #   paste0("item_value_", 0:(n_items_per_trial-1))
  # )
  #
  # results <- matrix(NA_real_, nrow = n, ncol = length(col_names))
  # colnames(results) <- col_names
  # results <- as.data.frame(results)
  #
  # # Simulate n trials
  # for (trial in 1:n) {
  #   # Get item values for this trial
  #   trial_item_values <- all_item_values[trial, ]
  #
  #   selections <- numeric(k)
  #   rts <- numeric(k)
  #
  #   # Initialize tracking variables
  #   remaining_items <- 1:n_items_per_trial
  #   total_time <- 0  # Cumulative time across all selections
  #   timeout <- FALSE
  #
  #   # Make k selections
  #   for (selection in 1:k) {
  #     # Reset evidence at the start of each selection
  #     evidence <- numeric(n_items_per_trial)
  #     time <- 0  # Time for this selection
  #
  #     # Accumulate evidence until threshold or timeout
  #     while (time < max_time) {
  #       time <- time + dt
  #
  #       # Compute drift rates for remaining items
  #       drifts <- numeric(n_items_per_trial)
  #       drifts[remaining_items] <- v * trial_item_values[remaining_items]
  #
  #       # Add noise component to remaining items
  #       noise <- s * sqrt(dt) * rnorm(n_items_per_trial)
  #
  #       # Update evidence for remaining items only
  #       evidence[remaining_items] <- evidence[remaining_items] +
  #         (drifts[remaining_items] * dt) +
  #         noise[remaining_items]
  #
  #       # Check if any remaining item crossed threshold
  #       if (any(evidence[remaining_items] >= threshold)) {
  #         # Find item with highest evidence
  #         winner_idx <- which.max(evidence[remaining_items])
  #         winner <- remaining_items[winner_idx]
  #
  #         # Record selection and timing
  #         selections[selection] <- winner
  #         total_time <- total_time + time
  #         rts[selection] <- total_time  # Raw RT without non-decision time
  #
  #         # Remove winner from remaining items
  #         remaining_items <- remaining_items[remaining_items != winner]
  #
  #         break  # Exit this selection
  #       }
  #     }
  #
  #     # Check for timeout during this selection
  #     if (time >= max_time) {
  #       timeout <- TRUE
  #       break
  #     }
  #   }
  #
  #   # Store results if no timeout occurred
  #   if (!timeout) {
  #     # Add non-decision time (t0) once after all selections are made
  #     rts <- rts + t0
  #
  #     # Store choices and RTs in the result (0-indexed for choices)
  #     results[trial, paste0("choice_", 1:k)] <- selections - 1  # Convert to 0-indexed
  #     results[trial, paste0("rt_", 1:k)] <- rts
  #   }
  #
  #   # Always add item values to the result
  #   for (i in 1:n_items_per_trial) {
  #     results[trial, paste0("item_value_", i-1)] <- trial_item_values[i]
  #   }
  # }
  #
  # return(results)
}

#' Sequential Start Over with Dependent Accumulation (SSODA)
#'
#' @description
#' Simulates a sequential choice process where evidence for each item
#' accumulates with dependency on other items' values. The model selects k items
#' sequentially from a set of n items, with evidence accumulation restarting for each selection.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times, applied once after all selections (default: 0.2)
#' @param tau Temperature parameter for sigmoid transformation (default: 10)
#' @param s Noise parameter for evidence accumulation (default: 1)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rSSODA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rSSODA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rSSODA(3)
#'
#' @export
rSSODA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, tau = 10, s = 1.0, dt = 0.001, max_time = 1000) {

  # Validate n
  if(!is.numeric(n) || n < 1 || n != round(n)) {
    stop("n must be a positive integer")
  }

  # Process item_values based on what's provided
  if (is.null(item_values)) {
    # Generate random values for each trial
    n_items_per_trial <- 4  # Default number of items
    all_item_values <- matrix(runif(n * n_items_per_trial, min = 0.01, max = 1.0),
                              nrow = n, ncol = n_items_per_trial)
    warning("Item values not provided. Generated random values for each trial.")
  } else if (is.vector(item_values)) {
    # Same item values for all trials
    n_items_per_trial <- length(item_values)
    all_item_values <- matrix(rep(item_values, n), nrow = n, byrow = TRUE)
  } else if (is.matrix(item_values) || is.data.frame(item_values)) {
    # Matrix/data.frame with different values for each trial
    if (nrow(item_values) != n) {
      stop(paste0("Number of rows in item_values (", nrow(item_values),
                  ") must match number of trials (", n, ")"))
    }
    all_item_values <- as.matrix(item_values)
    n_items_per_trial <- ncol(all_item_values)
  } else {
    stop("item_values must be NULL, a vector, a matrix, or a data frame")
  }

  # Check if there are enough items to select k
  if (k > n_items_per_trial) {
    stop(paste0("Cannot select ", k, " items from a set of ", n_items_per_trial, " items."))
  }

  # Pre-allocate results data frame
  col_names <- c(
    paste0("choice_", 1:k),
    paste0("rt_", 1:k),
    paste0("item_value_", 0:(n_items_per_trial-1))
  )

  results <- matrix(NA_real_, nrow = n, ncol = length(col_names))
  colnames(results) <- col_names
  results <- as.data.frame(results)

  # Simulate n trials
  for (trial in 1:n) {
    # Get item values for this trial
    trial_item_values <- all_item_values[trial, ]

    selections <- numeric(k)
    rts <- numeric(k)

    # Initialize tracking variables
    remaining_items <- 1:n_items_per_trial
    total_time <- 0  # Cumulative time across all selections
    timeout <- FALSE

    # Make k selections
    for (selection in 1:k) {
      # Reset evidence at the start of each selection
      evidence <- numeric(n_items_per_trial)
      time <- 0  # Time for this selection

      # Calculate drift rates for this selection based on remaining items
      drifts <- numeric(n_items_per_trial)

      for (j in remaining_items) {
        # Calculate relative signal - difference between this item and max of others
        other_items <- setdiff(remaining_items, j)
        if (length(other_items) > 0) {
          R_j <- trial_item_values[j] - max(trial_item_values[other_items])
        } else {
          R_j <- 0  # If no other items, use 0 (not relevant for last selection)
        }

        # Transform to decision signal using sigmoid
        D_j <- sigmoid(R_j, tau)

        # Set drift rate
        drifts[j] <- v * D_j
      }

      # Accumulate evidence until threshold or timeout
      while (time < max_time) {
        time <- time + dt

        # Add noise component to remaining items
        noise <- s * sqrt(dt) * rnorm(n_items_per_trial)

        # Update evidence for remaining items only (using fixed drift rates for this race)
        evidence[remaining_items] <- evidence[remaining_items] +
          (drifts[remaining_items] * dt) +
          noise[remaining_items]

        # Check if any remaining item crossed threshold
        if (any(evidence[remaining_items] >= threshold)) {
          # Find item with highest evidence
          winner_idx <- which.max(evidence[remaining_items])
          winner <- remaining_items[winner_idx]

          # Record selection and timing
          selections[selection] <- winner
          total_time <- total_time + time
          rts[selection] <- total_time  # Raw RT without non-decision time

          # Remove winner from remaining items
          remaining_items <- remaining_items[remaining_items != winner]

          break  # Exit this selection
        }
      }

      # Check for timeout during this selection
      if (time >= max_time) {
        timeout <- TRUE
        break
      }
    }

    # Store results if no timeout occurred
    if (!timeout) {
      # Add non-decision time (t0) once after all selections are made
      rts <- rts + t0

      # Store choices and RTs in the result (0-indexed for choices)
      results[trial, paste0("choice_", 1:k)] <- selections - 1  # Convert to 0-indexed
      results[trial, paste0("rt_", 1:k)] <- rts
    }

    # Always add item values to the result
    for (i in 1:n_items_per_trial) {
      results[trial, paste0("item_value_", i-1)] <- trial_item_values[i]
    }
  }

  return(results)
}

#' Parallel Carry Over with Independent Accumulation (PCOIA)
#'
#' @description
#' Simulates a parallel choice process where evidence for all items
#' accumulates simultaneously and independently. The model selects k items
#' from a set of n items, with evidence continuing to accumulate for remaining
#' items after each selection.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times (default: 0.2)
#' @param s Noise parameter for evidence accumulation (default: 1)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rPCOIA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rPCOIA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rPCOIA(3)
#'
#' @export
rPCOIA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, s = 1.0, dt = 0.001, max_time = 1000) {
  # Validate n
  if(!is.numeric(n) || n < 1 || n != round(n)) {
    stop("n must be a positive integer")
  }

  # Process item_values based on what's provided
  if (is.null(item_values)) {
    # Generate random values for each trial
    n_items_per_trial <- 4  # Default number of items
    all_item_values <- matrix(runif(n * n_items_per_trial, min = 0.01, max = 1.0),
                              nrow = n, ncol = n_items_per_trial)
    warning("Item values not provided. Generated random values for each trial.")
  } else if (is.vector(item_values)) {
    # Same item values for all trials
    n_items_per_trial <- length(item_values)
    all_item_values <- matrix(rep(item_values, n), nrow = n, byrow = TRUE)
  } else if (is.matrix(item_values) || is.data.frame(item_values)) {
    # Matrix/data.frame with different values for each trial
    if (nrow(item_values) != n) {
      stop(paste0("Number of rows in item_values (", nrow(item_values),
                  ") must match number of trials (", n, ")"))
    }
    all_item_values <- as.matrix(item_values)
    n_items_per_trial <- ncol(all_item_values)
  } else {
    stop("item_values must be NULL, a vector, a matrix, or a data frame")
  }

  # Check if there are enough items to select k
  if (k > n_items_per_trial) {
    stop(paste0("Cannot select ", k, " items from a set of ", n_items_per_trial, " items."))
  }

  # Pre-allocate results data frame
  col_names <- c(
    paste0("choice_", 1:k),
    paste0("rt_", 1:k),
    paste0("item_value_", 0:(n_items_per_trial-1))
  )

  results <- matrix(NA_real_, nrow = n, ncol = length(col_names))
  colnames(results) <- col_names
  results <- as.data.frame(results)

  # Simulate n trials
  for (trial in 1:n) {
    # Get item values for this trial
    trial_item_values <- all_item_values[trial, ]

    # Initialize variables for this trial
    evidence <- numeric(n_items_per_trial)
    selected_items <- integer(0)
    selections <- integer(k)
    rts <- numeric(k)
    selected_count <- 0
    time <- 0

    # Main simulation loop
    while (selected_count < k && time < max_time) {
      time <- time + dt

      # Compute drift rates for unselected items (independent)
      drifts <- numeric(n_items_per_trial)
      unselected <- setdiff(1:n_items_per_trial, selected_items)
      drifts[unselected] <- v * trial_item_values[unselected]

      # Update evidence for unselected items
      noise <- s * sqrt(dt) * rnorm(n_items_per_trial)
      evidence[unselected] <- evidence[unselected] + drifts[unselected] * dt + noise[unselected]

      # Check for items crossing threshold
      crossed <- which(evidence >= threshold & !(1:n_items_per_trial %in% selected_items))

      if (length(crossed) > 0) {
        # Sort by evidence level in case multiple items cross simultaneously
        crossed <- crossed[order(evidence[crossed], decreasing = TRUE)]

        for (item in crossed) {
          if (selected_count < k) {
            selected_count <- selected_count + 1
            selections[selected_count] <- item
            rts[selected_count] <- time  # Store raw RT without t0
            selected_items <- c(selected_items, item)
          }
        }
      }
    }

    # If we didn't time out and selected k items, add non-decision time and record
    if (!(time >= max_time && selected_count < k)) {
      # Add non-decision time (t0) once after all selections are made
      rts <- rts + t0

      # Store choices and RTs in the result (0-indexed for choices)
      results[trial, paste0("choice_", 1:k)] <- selections - 1  # Convert to 0-indexed
      results[trial, paste0("rt_", 1:k)] <- rts
    }

    # Always add item values to the result
    for (i in 1:n_items_per_trial) {
      results[trial, paste0("item_value_", i-1)] <- trial_item_values[i]
    }
  }

  return(results)
}

#' Parallel Carry Over with Dependent Accumulation (PCODA)
#'
#' @description
#' Simulates a parallel choice process where evidence for all items
#' accumulates simultaneously with dependency on other items' values.
#' The model selects k items from a set of n items, with evidence
#' continuing to accumulate for remaining items after each selection.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction time (default: 0.2)
#' @param tau Temperature parameter for sigmoid transformation (default: 10)
#' @param s Noise parameter for evidence accumulation (default: 1)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rPCODA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rPCODA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rPCODA(3)
#'
#' @export
rPCODA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, tau = 10, s = 1.0, dt = 0.001, max_time = 1000) {

  # Validate n
  if(!is.numeric(n) || n < 1 || n != round(n)) {
    stop("n must be a positive integer")
  }

  # Process item_values based on what's provided
  if (is.null(item_values)) {
    # Generate random values for each trial
    n_items_per_trial <- 4  # Default number of items
    all_item_values <- matrix(runif(n * n_items_per_trial, min = 0.01, max = 1.0),
                              nrow = n, ncol = n_items_per_trial)
    warning("Item values not provided. Generated random values for each trial.")
  } else if (is.vector(item_values)) {
    # Same item values for all trials
    n_items_per_trial <- length(item_values)
    all_item_values <- matrix(rep(item_values, n), nrow = n, byrow = TRUE)
  } else if (is.matrix(item_values) || is.data.frame(item_values)) {
    # Matrix/data.frame with different values for each trial
    if (nrow(item_values) != n) {
      stop(paste0("Number of rows in item_values (", nrow(item_values),
                  ") must match number of trials (", n, ")"))
    }
    all_item_values <- as.matrix(item_values)
    n_items_per_trial <- ncol(all_item_values)
  } else {
    stop("item_values must be NULL, a vector, a matrix, or a data frame")
  }

  # Check if there are enough items to select k
  if (k > n_items_per_trial) {
    stop(paste0("Cannot select ", k, " items from a set of ", n_items_per_trial, " items."))
  }

  # Pre-allocate results data frame
  col_names <- c(
    paste0("choice_", 1:k),
    paste0("rt_", 1:k),
    paste0("item_value_", 0:(n_items_per_trial-1))
  )

  results <- matrix(NA_real_, nrow = n, ncol = length(col_names))
  colnames(results) <- col_names
  results <- as.data.frame(results)

  # Simulate n trials
  for (trial in 1:n) {
    # Get item values for this trial
    trial_item_values <- all_item_values[trial, ]

    # Initialize variables for this trial
    evidence <- numeric(n_items_per_trial)
    selected_items <- integer(0)
    selections <- integer(k)
    rts <- numeric(k)
    selected_count <- 0
    time <- 0

    # Main simulation loop
    while (selected_count < k && time < max_time) {
      time <- time + dt

      # Compute drift rates for unselected items (dependent)
      drifts <- numeric(n_items_per_trial)
      unselected <- setdiff(1:n_items_per_trial, selected_items)

      for (j in unselected) {
        # Calculate relative signal - difference between this item and max of others
        other_items <- setdiff(unselected, j)
        if (length(other_items) > 0) {
          R_j <- trial_item_values[j] - max(trial_item_values[other_items])
        } else {
          R_j <- 0  # If no other items, use 0 (not relevant for last selection)
        }

        # Transform to decision signal using sigmoid
        D_j <- sigmoid(R_j, tau)

        # Set drift rate
        drifts[j] <- v * D_j
      }

      # Update evidence for unselected items
      noise <- s * sqrt(dt) * rnorm(n_items_per_trial)
      evidence[unselected] <- evidence[unselected] + drifts[unselected] * dt + noise[unselected]

      # Check for items crossing threshold
      crossed <- which(evidence >= threshold & !(1:n_items_per_trial %in% selected_items))

      if (length(crossed) > 0) {
        # Sort by evidence level in case multiple items cross simultaneously
        crossed <- crossed[order(evidence[crossed], decreasing = TRUE)]

        for (item in crossed) {
          if (selected_count < k) {
            selected_count <- selected_count + 1
            selections[selected_count] <- item
            rts[selected_count] <- time  # Store raw RT without t0
            selected_items <- c(selected_items, item)
          }
        }
      }
    }

    # If we didn't time out and selected k items, add non-decision time and record
    if (!(time >= max_time && selected_count < k)) {
      # Add non-decision time (t0) once after all selections are made
      rts <- rts + t0

      # Store choices and RTs in the result (0-indexed for choices)
      results[trial, paste0("choice_", 1:k)] <- selections - 1  # Convert to 0-indexed
      results[trial, paste0("rt_", 1:k)] <- rts
    }

    # Always add item values to the result
    for (i in 1:n_items_per_trial) {
      results[trial, paste0("item_value_", i-1)] <- trial_item_values[i]
    }
  }

  return(results)
}

#' Parallel Start Over with Independent Accumulation (PSOIA)
#'
#' @description
#' Simulates a parallel choice process where evidence for all items
#' accumulates simultaneously and independently. The model selects k items
#' from a set of n items, with evidence accumulation restarting after each selection.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times (default: 0.2)
#' @param s Noise parameter for evidence accumulation (default: 1)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rPSOIA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rPSOIA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rPSOIA(3)
#'
#' @export
rPSOIA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, s = 1.0, dt = 0.001, max_time = 1000) {
  # Validate n
  if(!is.numeric(n) || n < 1 || n != round(n)) {
    stop("n must be a positive integer")
  }

  # Process item_values based on what's provided
  if (is.null(item_values)) {
    # Generate random values for each trial
    n_items_per_trial <- 4  # Default number of items
    all_item_values <- matrix(runif(n * n_items_per_trial, min = 0.01, max = 1.0),
                              nrow = n, ncol = n_items_per_trial)
    warning("Item values not provided. Generated random values for each trial.")
  } else if (is.vector(item_values)) {
    # Same item values for all trials
    n_items_per_trial <- length(item_values)
    all_item_values <- matrix(rep(item_values, n), nrow = n, byrow = TRUE)
  } else if (is.matrix(item_values) || is.data.frame(item_values)) {
    # Matrix/data.frame with different values for each trial
    if (nrow(item_values) != n) {
      stop(paste0("Number of rows in item_values (", nrow(item_values),
                  ") must match number of trials (", n, ")"))
    }
    all_item_values <- as.matrix(item_values)
    n_items_per_trial <- ncol(all_item_values)
  } else {
    stop("item_values must be NULL, a vector, a matrix, or a data frame")
  }

  # Check if there are enough items to select k
  if (k > n_items_per_trial) {
    stop(paste0("Cannot select ", k, " items from a set of ", n_items_per_trial, " items."))
  }

  # Pre-allocate results data frame
  col_names <- c(
    paste0("choice_", 1:k),
    paste0("rt_", 1:k),
    paste0("item_value_", 0:(n_items_per_trial-1))
  )

  results <- matrix(NA_real_, nrow = n, ncol = length(col_names))
  colnames(results) <- col_names
  results <- as.data.frame(results)

  # Simulate n trials
  for (trial in 1:n) {
    # Get item values for this trial
    trial_item_values <- all_item_values[trial, ]

    # Initialize variables for this trial
    selections <- integer(k)
    rts <- numeric(k)
    selected_items <- integer(0)
    total_time <- 0
    timeout <- FALSE

    # Make k selections
    for (selection in 1:k) {
      # Reset evidence at the start of each selection
      evidence <- numeric(n_items_per_trial)
      time <- 0  # Time for this selection

      # Unselected items for this round
      unselected <- setdiff(1:n_items_per_trial, selected_items)

      # Continue until an item crosses threshold or we timeout
      while (time < max_time) {
        time <- time + dt

        # Compute drift rates for unselected items (independent)
        drifts <- numeric(n_items_per_trial)
        drifts[unselected] <- v * trial_item_values[unselected]

        # Update evidence for unselected items
        noise <- s * sqrt(dt) * rnorm(n_items_per_trial)
        evidence[unselected] <- evidence[unselected] + drifts[unselected] * dt + noise[unselected]

        # Check for items crossing threshold
        crossed <- which(evidence >= threshold & (1:n_items_per_trial %in% unselected))

        if (length(crossed) > 0) {
          # In parallel case, all items that cross at the same time should be processed
          # Sort by evidence level in case multiple items cross simultaneously
          crossed <- crossed[order(evidence[crossed], decreasing = TRUE)]

          # Take the first one in our sorted list that crossed threshold
          winner <- crossed[1]

          # Record selection and timing
          selections[selection] <- winner
          total_time <- total_time + time
          rts[selection] <- total_time  # Raw RT without t0
          selected_items <- c(selected_items, winner)

          break  # Exit this selection
        }
      }

      # Check for timeout during this selection
      if (time >= max_time) {
        timeout <- TRUE
        break
      }
    }

    # Store results if no timeout occurred
    if (!timeout) {
      # Add non-decision time (t0) once after all selections are made
      rts <- rts + t0

      # Store choices and RTs in the result (0-indexed for choices)
      results[trial, paste0("choice_", 1:k)] <- selections - 1  # Convert to 0-indexed
      results[trial, paste0("rt_", 1:k)] <- rts
    }

    # Always add item values to the result
    for (i in 1:n_items_per_trial) {
      results[trial, paste0("item_value_", i-1)] <- trial_item_values[i]
    }
  }

  return(results)
}

#' Parallel Start Over with Dependent Accumulation (PSODA)
#'
#' @description
#' Simulates a parallel choice process where evidence for all items
#' accumulates simultaneously with dependency on other items' values.
#' The model selects k items from a set of n items, with evidence
#' accumulation restarting after each selection.
#'
#' @param n Number of trials to simulate (default: 1)
#' @param item_values Numeric vector or matrix of item values/utilities:
#'        - If NULL, random values between 0.01 and 1.0 will be generated for each trial
#'        - If vector, the same values will be used for all trials
#'        - If matrix, each row provides values for one trial (n rows required)
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times (default: 0.2)
#' @param tau Temperature parameter for sigmoid transformation (default: 10)
#' @param s Noise parameter for evidence accumulation (default: 1)
#' @param dt Time step for simulation (default: 0.001)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @importFrom stats runif rnorm
#'
#' @return A data frame with n rows and 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs for a trial, all choice and rt values for that trial will be NA.
#'
#' @examples
#' # Simulate 5 trials, each with the same 5 item values
#' rPSODA(5, c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate 3 trials with different item values for each trial
#' item_matrix <- matrix(runif(12, 0.01, 1), nrow = 3, ncol = 4)
#' rPSODA(3, item_matrix)
#'
#' # Generate random item values for 3 trials
#' rPSODA(3)
#'
#' @export
rPSODA <- function(n = 1, item_values = NULL, k = 3, v = 1, threshold = 1,
                   t0 = 0.2, tau = 10, s = 1.0, dt = 0.001, max_time = 1000) {

  # Validate n
  if(!is.numeric(n) || n < 1 || n != round(n)) {
    stop("n must be a positive integer")
  }

  # Process item_values based on what's provided
  if (is.null(item_values)) {
    # Generate random values for each trial
    n_items_per_trial <- 4  # Default number of items
    all_item_values <- matrix(runif(n * n_items_per_trial, min = 0.01, max = 1.0),
                              nrow = n, ncol = n_items_per_trial)
    warning("Item values not provided. Generated random values for each trial.")
  } else if (is.vector(item_values)) {
    # Same item values for all trials
    n_items_per_trial <- length(item_values)
    all_item_values <- matrix(rep(item_values, n), nrow = n, byrow = TRUE)
  } else if (is.matrix(item_values) || is.data.frame(item_values)) {
    # Matrix/data.frame with different values for each trial
    if (nrow(item_values) != n) {
      stop(paste0("Number of rows in item_values (", nrow(item_values),
                  ") must match number of trials (", n, ")"))
    }
    all_item_values <- as.matrix(item_values)
    n_items_per_trial <- ncol(all_item_values)
  } else {
    stop("item_values must be NULL, a vector, a matrix, or a data frame")
  }

  # Check if there are enough items to select k
  if (k > n_items_per_trial) {
    stop(paste0("Cannot select ", k, " items from a set of ", n_items_per_trial, " items."))
  }

  # Pre-allocate results data frame
  col_names <- c(
    paste0("choice_", 1:k),
    paste0("rt_", 1:k),
    paste0("item_value_", 0:(n_items_per_trial-1))
  )

  results <- matrix(NA_real_, nrow = n, ncol = length(col_names))
  colnames(results) <- col_names
  results <- as.data.frame(results)

  # Simulate n trials
  for (trial in 1:n) {
    # Get item values for this trial
    trial_item_values <- all_item_values[trial, ]

    # Initialize variables for this trial
    selections <- integer(k)
    rts <- numeric(k)
    selected_items <- integer(0)
    total_time <- 0
    timeout <- FALSE

    # Make k selections
    for (selection in 1:k) {
      # Reset evidence at the start of each selection
      evidence <- numeric(n_items_per_trial)
      time <- 0  # Time for this selection

      # Unselected items for this round
      unselected <- setdiff(1:n_items_per_trial, selected_items)

      # Calculate drift rates for this selection based on remaining items
      drifts <- numeric(n_items_per_trial)

      for (j in unselected) {
        # Calculate relative signal - difference between this item and max of others
        other_items <- setdiff(unselected, j)
        if (length(other_items) > 0) {
          R_j <- trial_item_values[j] - max(trial_item_values[other_items])
        } else {
          R_j <- 0  # If no other items, use 0 (not relevant for last selection)
        }

        # Transform to decision signal using sigmoid
        D_j <- sigmoid(R_j, tau)

        # Set drift rate
        drifts[j] <- v * D_j
      }

      # Continue until an item crosses threshold or we timeout
      while (time < max_time) {
        time <- time + dt

        # Update evidence for unselected items (using fixed drift rates for this race)
        noise <- s * sqrt(dt) * rnorm(n_items_per_trial)
        evidence[unselected] <- evidence[unselected] + drifts[unselected] * dt + noise[unselected]

        # Check for items crossing threshold
        crossed <- which(evidence >= threshold & (1:n_items_per_trial %in% unselected))

        if (length(crossed) > 0) {
          # In parallel case, all items that cross at the same time should be processed
          # Sort by evidence level in case multiple items cross simultaneously
          crossed <- crossed[order(evidence[crossed], decreasing = TRUE)]

          # Take the first one in our sorted list that crossed threshold
          winner <- crossed[1]

          # Record selection and timing
          selections[selection] <- winner
          total_time <- total_time + time
          rts[selection] <- total_time  # Raw RT without t0
          selected_items <- c(selected_items, winner)

          break  # Exit this selection
        }
      }

      # Check for timeout during this selection
      if (time >= max_time) {
        timeout <- TRUE
        break
      }
    }

    # Store results if no timeout occurred
    if (!timeout) {
      # Add non-decision time (t0) once after all selections are made
      rts <- rts + t0

      # Store choices and RTs in the result (0-indexed for choices)
      results[trial, paste0("choice_", 1:k)] <- selections - 1  # Convert to 0-indexed
      results[trial, paste0("rt_", 1:k)] <- rts
    }

    # Always add item values to the result
    for (i in 1:n_items_per_trial) {
      results[trial, paste0("item_value_", i-1)] <- trial_item_values[i]
    }
  }

  return(results)
}

