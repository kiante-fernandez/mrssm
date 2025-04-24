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
  # Call the C++ implementation
  return(rSSODA_cpp(n = n,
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
  # Call the C++ implementation
  return(rPCOIA_cpp(n = n,
                    item_values = item_values,
                    k = k,
                    v = v,
                    threshold = threshold,
                    t0 = t0,
                    s = s,
                    dt = dt,
                    max_time = max_time,
                    batch_size = 100))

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
  # Call the C++ implementation
  return(rPCODA_cpp(n = n,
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
  # Call the C++ implementation
  return(rPSOIA_cpp(n = n,
                    item_values = item_values,
                    k = k,
                    v = v,
                    threshold = threshold,
                    t0 = t0,
                    s = s,
                    dt = dt,
                    max_time = max_time,
                    batch_size = 100))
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
  # Call the C++ implementation
  return(rPSODA_cpp(n = n,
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

