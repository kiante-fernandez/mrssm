#' Density Function for SCOIA Model
#'
#' @description
#' Estimates the probability density of observed choices and reaction times
#' under the Sequential Carry Over with Independent Accumulation model.
#'
#' @param rt Numeric vector of response times
#' @param choice Numeric vector of observed choices (0-indexed)
#' @param item_values Numeric vector of item values/utilities
#' @param v Drift rate scaling (default: 1)
#' @param threshold Evidence threshold (default: 1)
#' @param t0 Non-decision time (default: 0.2)
#' @param s Noise parameter (default: 1)
#' @param dt Time step (default: 0.01)
#' @param n_sim Number of simulations (default: 2000)
#' @param temperature Temperature parameter for soft matching (default: 0.5)
#' @param ordered Whether choice order matters (default: TRUE)
#' @param log Return log-density? (default: FALSE)
#'
#' @return Density or log-density value
#' @export
dSCOIA <- function(rt, choice, item_values,
                   v = 1, threshold = 1, t0 = 0.2, s = 1, dt = 0.001,
                   n_sim = 2000, temperature = 0.5, ordered = TRUE, log = FALSE) {

  # Input validation
  if (length(choice) != length(rt))
    stop("Choice and RT vectors must have equal length")
  k <- length(choice)
  choice <- as.integer(choice)

  # Check for duplicate choices
  if (length(unique(choice)) != length(choice)) {
    warning("Invalid choice sequence: contains duplicates")
    return(ifelse(log, -Inf, 0))
  }

  # Check that choices are within valid range
  if (any(choice < 0) || any(choice >= length(item_values))) {
    warning("Invalid choice sequence: index out of bounds")
    return(ifelse(log, -Inf, 0))
  }

  # Preserve random seed state
  if (exists(".Random.seed")) {
    old_seed <- .Random.seed
    on.exit(.Random.seed <- old_seed)
  }

  # Set appropriate max_time for simulation
  max_time <- max(max(rt) * 3, 10)

  # Simulate data from model
  sim_data <- rSCOIA(n = n_sim, item_values = item_values, k = k,
                     v = v, threshold = threshold, t0 = t0, s = s, dt = dt,
                     max_time = max_time)

  # Extract simulations with sufficient data
  choice_cols <- paste0("choice_", 1:k)
  rt_cols <- paste0("rt_", 1:k)
  valid <- rowSums(is.na(sim_data[, c(choice_cols, rt_cols)])) == 0

  # Check if we have enough valid simulations
  n_valid <- sum(valid)
  if (n_valid < 10) {
    warning("Too few valid simulations (", n_valid, " out of ", n_sim, ")")
    return(ifelse(log, -Inf, 0))
  }

  sim_choices <- as.matrix(sim_data[valid, choice_cols])
  sim_rts <- as.matrix(sim_data[valid, rt_cols])

  # Initialize log density
  log_density <- 0

  if (ordered) {
    #---------------------------------------
    # ORDERED MATCHING (EXACT SEQUENCE)
    #---------------------------------------

    # Calculate match score for each simulation
    match_score <- rowSums(t(t(sim_choices) == choice))

    # Weight by match score (using softmax with temperature)
    weights <- exp(match_score/temperature)
    norm_weights <- weights/sum(weights)

    # For each position, calculate RT density
    for (i in 1:k) {
      rt_i <- sim_rts[, i]

      # Calculate bandwidth using better method for small samples
      if (length(rt_i) >= 10) {
        bw <- try(stats::bw.SJ(rt_i), silent = TRUE)
        if (inherits(bw, "try-error") || is.na(bw) || bw <= 0) {
          bw <- stats::bw.nrd0(rt_i)
        }
      } else {
        bw <- stats::bw.nrd0(rt_i)
      }
      if (is.na(bw) || bw <= 0) bw <- 0.1

      # Calculate density
      rt_dens <- tryCatch({
        d <- stats::density(rt_i, weights = norm_weights, bw = bw,
                            from = max(0, min(rt_i)*0.5),
                            to = max(rt_i)*1.5, n = 1024)
        stats::approx(d$x, d$y, rt[i], rule = 2)$y
      }, error = function(e) {
        # Fallback to weighted normal
        w_mean <- sum(norm_weights * rt_i)
        w_var <- sum(norm_weights * (rt_i - w_mean)^2) + 1e-6
        stats::dnorm(rt[i], mean = w_mean, sd = sqrt(w_var))
      })

      # Add to log density
      log_density <- log_density + log(max(rt_dens, .Machine$double.eps))
    }

  } else {
    #---------------------------------------
    # UNORDERED MATCHING (SET OF ITEMS)
    #---------------------------------------

    # Get unique items in observed choices
    observed_items <- sort(choice)

    # Find simulations that exactly match the set of items (regardless of order)
    sim_item_sets <- apply(sim_choices, 1, function(x) {
      all(sort(x) == observed_items)
    })

    # Binary weights: 1 for exact item set matches, 0 otherwise
    # Then apply temperature to sharpen exact matches
    weights <- ifelse(sim_item_sets, 1, 0)
    weights <- exp(weights/temperature)
    norm_weights <- weights/sum(weights)

    # Calculate choice probability from weights
    choice_prob <- sum(weights[sim_item_sets]) / sum(weights)
    if (is.na(choice_prob) || choice_prob <= 0) choice_prob <- 1/(2*n_valid)
    log_density <- log_density + log(choice_prob)

    # Find matching simulations
    matching_sims <- which(sim_item_sets)

    if (length(matching_sims) >= 5) {
      # Initialize rt_data_by_pos with empty vectors for all positions
      rt_data_by_pos <- vector("list", k)
      for (i in 1:k) {
        rt_data_by_pos[[i]] <- numeric(0)
      }

      # Collect RTs for aligned sequences from matching simulations
      for (sim_idx in matching_sims) {
        sim_seq <- sim_choices[sim_idx, ]

        # For each observed choice, find its position in this simulation
        for (i in 1:k) {
          item_i <- choice[i]
          pos_i <- which(sim_seq == item_i)

          if (length(pos_i) == 1) {
            # Extract RT for this item at this position
            rt_data_by_pos[[i]] <- c(rt_data_by_pos[[i]], sim_rts[sim_idx, pos_i])
          }
        }
      }

      # Calculate RT density for each position
      for (i in 1:k) {
        position_rts <- rt_data_by_pos[[i]]

        # Check if we have enough data for this position
        if (length(position_rts) >= 5) {
          # Calculate bandwidth using better method for small samples
          if (length(position_rts) >= 10) {
            bw <- try(stats::bw.SJ(position_rts), silent = TRUE)
            if (inherits(bw, "try-error") || is.na(bw) || bw <= 0) {
              bw <- stats::bw.nrd0(position_rts)
            }
          } else {
            bw <- stats::bw.nrd0(position_rts)
          }
          if (is.na(bw) || bw <= 0) bw <- 0.1

          # Calculate density
          rt_dens <- tryCatch({
            d <- stats::density(position_rts, bw = bw,
                                from = max(0, min(position_rts)*0.5),
                                to = max(position_rts)*1.5, n = 1024)
            stats::approx(d$x, d$y, rt[i], rule = 2)$y
          }, error = function(e) {
            # Fallback to normal approximation
            stats::dnorm(rt[i], mean = mean(position_rts),
                         sd = max(stats::sd(position_rts), 0.01))
          })
        } else {
          # Sparse data: use all RTs from matching simulations with position information
          all_pos_rts <- unlist(rt_data_by_pos)

          if (length(all_pos_rts) >= 5) {
            # Use hierarchical shrinkage if we have some position-specific data
            if (length(position_rts) > 0) {
              local_mean <- mean(position_rts)
              local_sd <- max(stats::sd(position_rts), 0.01)
              global_mean <- mean(all_pos_rts)
              global_sd <- max(stats::sd(all_pos_rts), 0.01)

              # Blend based on sample size (more shrinkage for smaller samples)
              shrinkage <- 5 / (5 + length(position_rts))
              mean_est <- (1 - shrinkage) * local_mean + shrinkage * global_mean
              sd_est <- sqrt((1 - shrinkage) * local_sd^2 + shrinkage * global_sd^2)

              rt_dens <- stats::dnorm(rt[i], mean = mean_est, sd = sd_est)
            } else {
              # No data for this position, use global mean
              rt_dens <- stats::dnorm(rt[i], mean = mean(all_pos_rts),
                                      sd = max(stats::sd(all_pos_rts), 0.01))
            }
          } else {
            # Extreme sparsity: use all simulation RTs with position matching
            all_pos_i_rts <- sim_rts[, i]
            rt_dens <- tryCatch({
              d <- stats::density(all_pos_i_rts, weights = norm_weights,
                                  from = max(0, min(all_pos_i_rts)*0.5),
                                  to = max(all_pos_i_rts)*1.5, n = 1024)
              stats::approx(d$x, d$y, rt[i], rule = 2)$y
            }, error = function(e) {
              # Ultimate fallback
              w_mean <- sum(norm_weights * all_pos_i_rts)
              w_var <- sum(norm_weights * (all_pos_i_rts - w_mean)^2) + 1e-6
              stats::dnorm(rt[i], mean = w_mean, sd = sqrt(w_var))
            })
          }
        }

        # Add to log density
        log_density <- log_density + log(max(rt_dens, .Machine$double.eps))
      }
    } else {
      # Too few matching simulations - use position-specific weighted KDE
      for (i in 1:k) {
        rt_i <- sim_rts[, i]

        # Calculate bandwidth
        if (length(rt_i) >= 10) {
          bw <- try(stats::bw.SJ(rt_i), silent = TRUE)
          if (inherits(bw, "try-error") || is.na(bw) || bw <= 0) {
            bw <- stats::bw.nrd0(rt_i)
          }
        } else {
          bw <- stats::bw.nrd0(rt_i)
        }
        if (is.na(bw) || bw <= 0) bw <- 0.1

        # Calculate density
        rt_dens <- tryCatch({
          d <- stats::density(rt_i, weights = norm_weights, bw = bw,
                              from = max(0, min(rt_i)*0.5),
                              to = max(rt_i)*1.5, n = 1024)
          stats::approx(d$x, d$y, rt[i], rule = 2)$y
        }, error = function(e) {
          # Fallback
          w_mean <- sum(norm_weights * rt_i)
          w_var <- sum(norm_weights * (rt_i - w_mean)^2) + 1e-6
          stats::dnorm(rt[i], mean = w_mean, sd = sqrt(w_var))
        })

        # Add to log density
        log_density <- log_density + log(max(rt_dens, .Machine$double.eps))
      }
    }
  }

  # Return result
  if (log) {
    return(log_density)
  } else {
    return(exp(log_density))
  }
}
