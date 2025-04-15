#' Sequential Carry Over with Independent Accumulation (SCOIA)
#'
#' @description
#' Simulates a sequential choice process where evidence for each item
#' accumulates independently over time until a threshold is reached.
#' The model selects k items sequentially from a set of n items.
#'
#' @param item_values Numeric vector of values/utilities for each item. If not provided,
#'        4 random values between 0.01 and 1.0 will be generated.
#' @param k Number of items to select (default: 3)
#' @param v Numeric scalar for drift rate scaling (default: 1)
#' @param threshold Evidence threshold for selection (default: 1)
#' @param t0 Non-decision time added to reaction times, applied once after all selections (default: 0.2)
#' @param s Noise parameter for evidence accumulation (default: 0.1)
#' @param dt Time step for simulation (default: 0.01)
#' @param max_time Maximum simulation time (default: 1000)
#'
#' @return A data frame with 2*k columns plus item value columns:
#'   \item{choice_1, choice_2, ..., choice_k}{The indices of the selected items (0-indexed)}
#'   \item{rt_1, rt_2, ..., rt_k}{The corresponding reaction times for each selection}
#'   \item{item_value_0, item_value_1, ...}{The values of each item used in the simulation (0-indexed)}
#'   If timeout occurs before k selections are made, all choice and rt values will be NA.
#'
#' @examples
#' # Simulate choices among 5 items with values 0.2, 0.4, 0.6, 0.8, 1.0
#' rSCOIA(c(0.2, 0.4, 0.6, 0.8, 1.0))
#'
#' # Simulate selecting only 2 items
#' rSCOIA(c(0.2, 0.4, 0.6, 0.8, 1.0), k = 2)
#'
#' # Will generate 4 random item values and issue a warning
#' rSCOIA()
#'
#' @export
rSCOIA <- function(item_values = NULL, k = 3, v = 1, threshold = 1, t0 = 0.2, s = 0.1, dt = 0.01, max_time = 1000) {
  # Check if item_values is missing or NULL and generate default values if needed
  if (is.null(item_values)) {
    item_values <- runif(4, min = 0.01, max = 1.0)
    warning("Item values not provided. Generated random values: ",
            paste(round(item_values, 3), collapse=", "))
  }

  n_items <- length(item_values)

  # Check if there are enough items to select k
  if (k > n_items) {
    stop(paste0("Cannot select ", k, " items from a set of ", n_items, " items."))
  }

  selections <- numeric(k)
  rts <- numeric(k)

  # Initialize evidence for all items
  evidence <- numeric(n_items)
  remaining_items <- 1:n_items
  selected_count <- 0
  time <- 0  # Continuous time across all selections

  while(selected_count < k && time < max_time) {
    time <- time + dt

    # Compute drift rates for remaining items (independent)
    drifts <- numeric(n_items)
    drifts[remaining_items] <- v * item_values[remaining_items]

    # Update evidence for remaining items only
    deltas <- drifts * dt + s * sqrt(dt) * rnorm(n_items)
    evidence[remaining_items] <- evidence[remaining_items] + deltas[remaining_items]

    # Check if any remaining item crossed threshold
    if(any(evidence[remaining_items] >= threshold)) {
      winner <- remaining_items[which.max(evidence[remaining_items])]
      selected_count <- selected_count + 1
      selections[selected_count] <- winner
      rts[selected_count] <- time  # Store raw RT without adding t0 yet
      remaining_items <- remaining_items[remaining_items != winner]
    }
  }

  # If timeout or not enough selections, return NA
  if(time >= max_time && selected_count < k) {
    # Create a data frame with NAs for choices and RTs
    result <- data.frame(matrix(NA_real_, nrow = 1, ncol = 2*k))
    colnames(result) <- c(paste0("choice_", 1:k), paste0("rt_", 1:k))

    # Add item values to the result with 0-indexed column names
    for (i in 1:n_items) {
      result[[paste0("item_value_", i-1)]] <- item_values[i]
    }

    return(result)
  }

  # Add non-decision time (t0) once after all selections are made
  rts <- rts + t0

  # Create the output data frame with choices and RTs
  out <- data.frame(t(selections - 1), t(rts))
  colnames(out) <- c(paste0("choice_", 1:k), paste0("rt_", 1:k))

  # Add item values to the output with 0-indexed column names
  for (i in 1:n_items) {
    out[[paste0("item_value_", i-1)]] <- item_values[i]
  }

  return(out)
}
