#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// Helper function for sigmoid transformation
inline double sigmoid(double x, double tau) {
  return 1.0 / (1.0 + std::exp(-tau * x));
}

// [[Rcpp::export]]
DataFrame rSCOIA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);

    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }

    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Pre-allocate evidence vector for all trials
  NumericVector evidence(n_items_per_trial);

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    // Reset tracking for this trial
    std::fill(evidence.begin(), evidence.end(), 0.0);
    LogicalVector active(n_items_per_trial, true);
    int selected_count = 0;
    double time = 0.0;

    // Main simulation loop
    while (selected_count < k && time < max_time) {
      // Process in batches for efficiency
      for (int step = 0; step < batch_size; step++) {
        if (selected_count >= k || time >= max_time) break;

        time += dt;

        // Update evidence for active items
        for (int i = 0; i < n_items_per_trial; i++) {
          if (active[i]) {
            double drift = v * all_item_values(trial, i) * dt;
            double noise = noise_factor * R::norm_rand();
            evidence[i] += drift + noise;

            // Check threshold crossing immediately
            if (evidence[i] >= threshold) {
              // Record selection (0-indexed for R output)
              as<NumericVector>(result_list[selected_count])[trial] = i;
              as<NumericVector>(result_list[k + selected_count])[trial] = time;

              // Remove winner from active items
              active[i] = false;

              selected_count++;
              if (selected_count >= k) break;

              // Restart search for next item (more efficient than finishing loop)
              i = -1;
            }
          }
        }
      }
    }

    // If we didn't time out, add non-decision time
    if (!(time >= max_time && selected_count < k)) {
      for (int i = 0; i < selected_count; i++) {
        as<NumericVector>(result_list[k + i])[trial] += t0;
      }
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}

// [[Rcpp::export]]
DataFrame rSCODA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double tau = 10.0,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {
  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }
  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    std::vector<int> remaining_items;
    for (int i = 0; i < n_items_per_trial; i++) {
      remaining_items.push_back(i);
    }

    std::vector<int> selections;
    std::vector<double> rts;

    double time = 0.0;

    // Continue until k items are selected or time runs out
    while (selections.size() < static_cast<size_t>(k) && time < max_time) {
      // Initialize evidence for all remaining items
      std::vector<double> evidence(remaining_items.size(), 0.0);
      bool item_selected = false;

      // Continue accumulating evidence until one item crosses threshold
      while (!item_selected && time < max_time) {
        time += dt;

        // Calculate drift rates for all remaining items
        std::vector<double> drifts(remaining_items.size(), 0.0);

        for (size_t i = 0; i < remaining_items.size(); i++) {
          int item = remaining_items[i];
          double relative_signal = 0.0;

          // Only compare to other items if there are any left
          if (remaining_items.size() > 1) {
            // Find max value among other remaining items
            double max_other_value = -std::numeric_limits<double>::infinity();

            for (size_t j = 0; j < remaining_items.size(); j++) {
              if (j != i) {
                int other_item = remaining_items[j];
                if (all_item_values(trial, other_item) > max_other_value) {
                  max_other_value = all_item_values(trial, other_item);
                }
              }
            }

            // Calculate relative signal
            relative_signal = all_item_values(trial, item) - max_other_value;
          }

          // Apply sigmoid transformation
          double decision_signal = sigmoid(relative_signal, tau);

          // Set drift rate
          drifts[i] = v * decision_signal;
        }

        // Update evidence for all remaining items
        for (size_t i = 0; i < remaining_items.size(); i++) {
          double noise = noise_factor * R::norm_rand();
          evidence[i] += drifts[i] * dt + noise;

          // Check if this item crossed threshold
          if (evidence[i] >= threshold) {
            int selected_item = remaining_items[i];
            selections.push_back(selected_item);
            rts.push_back(time);

            // Remove the selected item
            remaining_items.erase(remaining_items.begin() + i);

            item_selected = true;
            break;
          }
        }
      }

      // If time ran out before selecting an item, break the loop
      if (time >= max_time) {
        break;
      }
    }

    // If we didn't time out and selected k items, add non-decision time and record results
    if (selections.size() == static_cast<size_t>(k)) {
      for (int i = 0; i < k; i++) {
        // Add non-decision time to all RTs
        rts[i] += t0;

        // Store results (selections are 0-indexed)
        as<NumericVector>(result_list[i])[trial] = selections[i];
        as<NumericVector>(result_list[k + i])[trial] = rts[i];
      }
    }

    // Store item values
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}

// [[Rcpp::export]]
DataFrame rSSOIA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    std::vector<int> remaining_items;
    for (int i = 0; i < n_items_per_trial; i++) {
      remaining_items.push_back(i);
    }

    double total_time = 0.0;
    bool timeout = false;

    // Make k selections
    for (int selection = 0; selection < k; selection++) {
      // Reset evidence for this selection
      std::vector<double> evidence(n_items_per_trial, 0.0);
      double time = 0.0;
      bool item_selected = false;

      // Accumulate evidence until threshold or timeout
      while (!item_selected && time < max_time) {
        // Process in batches for efficiency
        for (int step = 0; step < batch_size; step++) {
          if (item_selected || time >= max_time) break;

          time += dt;

          // Update evidence for remaining items
          for (size_t i = 0; i < remaining_items.size(); i++) {
            int item = remaining_items[i];
            double drift = v * all_item_values(trial, item) * dt;
            double noise = noise_factor * R::norm_rand();
            evidence[item] += drift + noise;

            // Check threshold crossing
            if (evidence[item] >= threshold) {
              // Record selection
              as<NumericVector>(result_list[selection])[trial] = item;
              total_time += time;
              as<NumericVector>(result_list[k + selection])[trial] = total_time;

              // Remove selected item from remaining items
              remaining_items.erase(remaining_items.begin() + i);
              item_selected = true;
              break;
            }
          }
        }
      }

      // Check for timeout
      if (time >= max_time && !item_selected) {
        timeout = true;
        break;
      }
    }

    // If we didn't timeout and selected k items, add non-decision time
    if (!timeout) {
      // Add non-decision time (t0) to all RTs
      for (int i = 0; i < k; i++) {
        as<NumericVector>(result_list[k + i])[trial] += t0;
      }
    } else {
      // If timeout occurred, set all choices and RTs to NA
      for (int i = 0; i < k; i++) {
        as<NumericVector>(result_list[i])[trial] = NA_REAL;
        as<NumericVector>(result_list[k + i])[trial] = NA_REAL;
      }
    }

    // Always add item values to the result
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}

// [[Rcpp::export]]
DataFrame rSSODA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double tau = 10.0,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    std::vector<int> remaining_items;
    for (int i = 0; i < n_items_per_trial; i++) {
      remaining_items.push_back(i);
    }

    double total_time = 0.0;
    bool timeout = false;

    // Make k selections
    for (int selection = 0; selection < k; selection++) {
      // Reset evidence for this selection
      std::vector<double> evidence(n_items_per_trial, 0.0);
      std::vector<double> drifts(n_items_per_trial, 0.0);
      double time = 0.0;
      bool item_selected = false;

      // Calculate drift rates for this selection based on remaining items
      for (size_t i = 0; i < remaining_items.size(); i++) {
        int item = remaining_items[i];
        double relative_signal = 0.0;

        // Calculate relative signal - difference between this item and max of others
        if (remaining_items.size() > 1) {
          double max_other_value = -std::numeric_limits<double>::infinity();

          for (size_t j = 0; j < remaining_items.size(); j++) {
            if (j != i) {
              int other_item = remaining_items[j];
              if (all_item_values(trial, other_item) > max_other_value) {
                max_other_value = all_item_values(trial, other_item);
              }
            }
          }

          relative_signal = all_item_values(trial, item) - max_other_value;
        }

        // Apply sigmoid transformation
        double decision_signal = 1.0 / (1.0 + std::exp(-tau * relative_signal));

        // Set drift rate
        drifts[item] = v * decision_signal;
      }

      // Accumulate evidence until threshold or timeout
      while (!item_selected && time < max_time) {
        // Process in batches for efficiency
        for (int step = 0; step < batch_size; step++) {
          if (item_selected || time >= max_time) break;

          time += dt;

          // Update evidence for remaining items
          for (size_t i = 0; i < remaining_items.size(); i++) {
            int item = remaining_items[i];
            double drift = drifts[item] * dt;
            double noise = noise_factor * R::norm_rand();
            evidence[item] += drift + noise;

            // Check threshold crossing
            if (evidence[item] >= threshold) {
              // Record selection
              as<NumericVector>(result_list[selection])[trial] = item;
              total_time += time;
              as<NumericVector>(result_list[k + selection])[trial] = total_time;

              // Remove selected item from remaining items
              remaining_items.erase(remaining_items.begin() + i);
              item_selected = true;
              break;
            }
          }
        }
      }

      // Check for timeout
      if (time >= max_time && !item_selected) {
        timeout = true;
        break;
      }
    }

    // If we didn't timeout and selected k items, add non-decision time
    if (!timeout) {
      // Add non-decision time (t0) to all RTs
      for (int i = 0; i < k; i++) {
        as<NumericVector>(result_list[k + i])[trial] += t0;
      }
    } else {
      // If timeout occurred, set all choices and RTs to NA
      for (int i = 0; i < k; i++) {
        as<NumericVector>(result_list[i])[trial] = NA_REAL;
        as<NumericVector>(result_list[k + i])[trial] = NA_REAL;
      }
    }

    // Always add item values to the result
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}

// [[Rcpp::export]]
DataFrame rPCOIA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    // Initialize evidence vector
    std::vector<double> evidence(n_items_per_trial, 0.0);

    // Keep track of selected items
    std::vector<bool> selected(n_items_per_trial, false);

    int selected_count = 0;
    double time = 0.0;

    // Record choices and reaction times
    std::vector<int> choices;
    std::vector<double> rts;

    // Continue until k items are selected or timeout
    while (selected_count < k && time < max_time) {
      // Process in batches for efficiency
      for (int step = 0; step < batch_size; step++) {
        if (selected_count >= k || time >= max_time) break;

        time += dt;

        // Calculate drift rates for unselected items
        for (int i = 0; i < n_items_per_trial; i++) {
          if (!selected[i]) {
            double drift = v * all_item_values(trial, i) * dt;
            double noise = noise_factor * R::norm_rand();
            evidence[i] += drift + noise;

            // Check if threshold was crossed
            if (evidence[i] >= threshold) {
              // Mark as selected
              selected[i] = true;

              // Record choice and reaction time
              choices.push_back(i);
              rts.push_back(time);

              selected_count++;

              // Break if we've selected enough items
              if (selected_count >= k) break;
            }
          }
        }
      }
    }

    // If we selected enough items, store the results
    if (selected_count == k) {
      // Add non-decision time to all reaction times
      for (int i = 0; i < k; i++) {
        rts[i] += t0;

        // Store in result data frame
        as<NumericVector>(result_list[i])[trial] = choices[i];
        as<NumericVector>(result_list[k + i])[trial] = rts[i];
      }
    }

    // Always add item values to the result
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}


// [[Rcpp::export]]
DataFrame rPCODA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double tau = 10.0,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    // Initialize evidence vector
    std::vector<double> evidence(n_items_per_trial, 0.0);

    // Keep track of selected items
    std::vector<bool> selected(n_items_per_trial, false);

    int selected_count = 0;
    double time = 0.0;

    // Record choices and reaction times
    std::vector<int> choices;
    std::vector<double> rts;

    // Continue until k items are selected or timeout
    while (selected_count < k && time < max_time) {
      // Compute drift rates for unselected items (dependent on relative values)
      std::vector<double> drifts(n_items_per_trial, 0.0);

      for (int i = 0; i < n_items_per_trial; i++) {
        if (!selected[i]) {
          // Calculate relative signal - difference between this item and max of others
          double relative_signal = 0.0;

          // Find unselected items other than i
          std::vector<int> other_unselected;
          for (int j = 0; j < n_items_per_trial; j++) {
            if (!selected[j] && j != i) {
              other_unselected.push_back(j);
            }
          }

          // If there are other unselected items, compute max value
          if (!other_unselected.empty()) {
            double max_other_value = -std::numeric_limits<double>::infinity();

            for (int j : other_unselected) {
              if (all_item_values(trial, j) > max_other_value) {
                max_other_value = all_item_values(trial, j);
              }
            }

            relative_signal = all_item_values(trial, i) - max_other_value;
          }

          // Apply sigmoid transformation
          double decision_signal = 1.0 / (1.0 + std::exp(-tau * relative_signal));

          // Set drift rate
          drifts[i] = v * decision_signal;
        }
      }

      // Process in batches for efficiency
      for (int step = 0; step < batch_size; step++) {
        if (selected_count >= k || time >= max_time) break;

        time += dt;

        // Update evidence for unselected items
        for (int i = 0; i < n_items_per_trial; i++) {
          if (!selected[i]) {
            double drift = drifts[i] * dt;
            double noise = noise_factor * R::norm_rand();
            evidence[i] += drift + noise;

            // Check if threshold was crossed
            if (evidence[i] >= threshold) {
              // Mark as selected
              selected[i] = true;

              // Record choice and reaction time
              choices.push_back(i);
              rts.push_back(time);

              selected_count++;

              // Break if we've selected enough items
              if (selected_count >= k) break;

              // Recompute drift rates for next step since selection changed
              break;
            }
          }
        }
      }
    }

    // If we selected enough items, store the results
    if (selected_count == k) {
      // Add non-decision time to all reaction times
      for (int i = 0; i < k; i++) {
        rts[i] += t0;

        // Store in result data frame
        as<NumericVector>(result_list[i])[trial] = choices[i];
        as<NumericVector>(result_list[k + i])[trial] = rts[i];
      }
    }

    // Always add item values to the result
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}

// [[Rcpp::export]]
DataFrame rPSOIA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    // Keep track of selected items
    std::vector<bool> selected(n_items_per_trial, false);

    int selected_count = 0;
    double total_time = 0.0;
    bool timeout = false;

    // Record choices and reaction times
    std::vector<int> choices;
    std::vector<double> rts;

    // Make k selections
    for (int selection = 0; selection < k; selection++) {
      // RESET evidence for this selection
      std::vector<double> evidence(n_items_per_trial, 0.0);
      double time = 0.0;
      bool item_selected = false;

      // Continue until an item is selected or timeout
      while (!item_selected && time < max_time) {
        // Process in batches for efficiency
        for (int step = 0; step < batch_size; step++) {
          if (item_selected || time >= max_time) break;

          time += dt;

          // Update evidence for unselected items
          for (int i = 0; i < n_items_per_trial; i++) {
            if (!selected[i]) {
              double drift = v * all_item_values(trial, i) * dt;
              double noise = noise_factor * R::norm_rand();
              evidence[i] += drift + noise;

              // Check if threshold was crossed
              if (evidence[i] >= threshold) {
                // Mark as selected
                selected[i] = true;

                // Record choice and reaction time
                choices.push_back(i);
                total_time += time;
                rts.push_back(total_time);

                selected_count++;
                item_selected = true;
                break;
              }
            }
          }
        }
      }

      // Check for timeout
      if (time >= max_time && !item_selected) {
        timeout = true;
        break;
      }
    }

    // If we selected enough items without timeout, store the results
    if (!timeout && selected_count == k) {
      // Add non-decision time to all reaction times
      for (int i = 0; i < k; i++) {
        rts[i] += t0;

        // Store in result data frame
        as<NumericVector>(result_list[i])[trial] = choices[i];
        as<NumericVector>(result_list[k + i])[trial] = rts[i];
      }
    }

    // Always add item values to the result
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}

// [[Rcpp::export]]
DataFrame rPSODA_cpp(int n = 1,
                     SEXP item_values = R_NilValue,
                     int k = 3,
                     double v = 1.0,
                     double threshold = 1.0,
                     double t0 = 0.2,
                     double tau = 10.0,
                     double s = 1.0,
                     double dt = 0.001,
                     double max_time = 1000.0,
                     int batch_size = 100) {

  // Parameter validation
  if(n < 1 || n != int(n)) {
    stop("n must be a positive integer");
  }

  if(k < 1) {
    stop("k must be at least 1");
  }

  int n_items_per_trial;
  NumericMatrix all_item_values;

  // Process item_values based on what's provided
  if (Rf_isNull(item_values)) {
    // Generate random values for each trial
    n_items_per_trial = 4;  // Default number of items
    all_item_values = NumericMatrix(n, n_items_per_trial);
    GetRNGstate();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n_items_per_trial; j++) {
        all_item_values(i, j) = R::runif(0.01, 1.0);
      }
    }
    PutRNGstate();
    Rcpp::warning("Item values not provided. Generated random values for each trial.");
  } else if (TYPEOF(item_values) == REALSXP) {
    if (Rf_isMatrix(item_values)) {
      // Matrix with different values for each trial
      NumericMatrix mat(item_values);
      if (mat.nrow() != n) {
        stop("Number of rows in item_values must match number of trials");
      }
      all_item_values = mat;
      n_items_per_trial = mat.ncol();
    } else {
      // Vector of values to repeat for each trial
      NumericVector vec(item_values);
      n_items_per_trial = vec.size();
      all_item_values = NumericMatrix(n, n_items_per_trial);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n_items_per_trial; j++) {
          all_item_values(i, j) = vec[j];
        }
      }
    }
  } else {
    stop("item_values must be NULL, a vector, or a matrix");
  }

  // Check if there are enough items to select k
  if (k > n_items_per_trial) {
    std::string error_msg = "Cannot select " + std::to_string(k) +
      " items from a set of " + std::to_string(n_items_per_trial) +
      " items.";
    stop(error_msg);
  }

  // Pre-calculate constants
  double noise_factor = s * sqrt(dt);

  // Create result vectors with NA as default
  List result_list = List::create();
  CharacterVector col_names;

  // Initialize choice and rt vectors
  for (int i = 0; i < k; i++) {
    // Add choice column
    NumericVector choice_col(n, NA_REAL);
    char choice_name[20];
    snprintf(choice_name, sizeof(choice_name), "choice_%d", i+1);
    result_list.push_back(choice_col);
    col_names.push_back(choice_name);
  }

  for (int i = 0; i < k; i++) {
    // Add rt column
    NumericVector rt_col(n, NA_REAL);
    char rt_name[20];
    snprintf(rt_name, sizeof(rt_name), "rt_%d", i+1);
    result_list.push_back(rt_col);
    col_names.push_back(rt_name);
  }

  // Add item value columns
  for (int i = 0; i < n_items_per_trial; i++) {
    NumericVector value_col(n);
    char value_name[20];
    snprintf(value_name, sizeof(value_name), "item_value_%d", i);
    for (int j = 0; j < n; j++) {
      value_col[j] = all_item_values(j, i);
    }
    result_list.push_back(value_col);
    col_names.push_back(value_name);
  }

  // Set column names
  result_list.attr("names") = col_names;

  // Set up RNG
  GetRNGstate();

  // Run the simulation
  for (int trial = 0; trial < n; trial++) {
    // Keep track of selected items
    std::vector<bool> selected(n_items_per_trial, false);

    int selected_count = 0;
    double total_time = 0.0;
    bool timeout = false;

    // Record choices and reaction times
    std::vector<int> choices;
    std::vector<double> rts;

    // Make k selections
    for (int selection = 0; selection < k; selection++) {
      // RESET evidence for this selection
      std::vector<double> evidence(n_items_per_trial, 0.0);
      double time = 0.0;
      bool item_selected = false;

      // Calculate drift rates based on relative values of remaining items
      std::vector<double> drifts(n_items_per_trial, 0.0);

      for (int i = 0; i < n_items_per_trial; i++) {
        if (!selected[i]) {
          // Calculate relative signal - difference between this item and max of others
          double relative_signal = 0.0;

          // Find unselected items other than i
          std::vector<int> other_unselected;
          for (int j = 0; j < n_items_per_trial; j++) {
            if (!selected[j] && j != i) {
              other_unselected.push_back(j);
            }
          }

          // If there are other unselected items, compute max value
          if (!other_unselected.empty()) {
            double max_other_value = -std::numeric_limits<double>::infinity();

            for (int j : other_unselected) {
              if (all_item_values(trial, j) > max_other_value) {
                max_other_value = all_item_values(trial, j);
              }
            }

            relative_signal = all_item_values(trial, i) - max_other_value;
          }

          // Apply sigmoid transformation
          double decision_signal = 1.0 / (1.0 + std::exp(-tau * relative_signal));

          // Set drift rate
          drifts[i] = v * decision_signal;
        }
      }

      // Continue until an item is selected or timeout
      while (!item_selected && time < max_time) {
        // Process in batches for efficiency
        for (int step = 0; step < batch_size; step++) {
          if (item_selected || time >= max_time) break;

          time += dt;

          // Update evidence for unselected items
          for (int i = 0; i < n_items_per_trial; i++) {
            if (!selected[i]) {
              double drift = drifts[i] * dt;
              double noise = noise_factor * R::norm_rand();
              evidence[i] += drift + noise;

              // Check if threshold was crossed
              if (evidence[i] >= threshold) {
                // Mark as selected
                selected[i] = true;

                // Record choice and reaction time
                choices.push_back(i);
                total_time += time;
                rts.push_back(total_time);

                selected_count++;
                item_selected = true;
                break;
              }
            }
          }
        }
      }

      // Check for timeout
      if (time >= max_time && !item_selected) {
        timeout = true;
        break;
      }
    }

    // If we selected enough items without timeout, store the results
    if (!timeout && selected_count == k) {
      // Add non-decision time to all reaction times
      for (int i = 0; i < k; i++) {
        rts[i] += t0;

        // Store in result data frame
        as<NumericVector>(result_list[i])[trial] = choices[i];
        as<NumericVector>(result_list[k + i])[trial] = rts[i];
      }
    }

    // Always add item values to the result
    for (int i = 0; i < n_items_per_trial; i++) {
      as<NumericVector>(result_list[2*k + i])[trial] = all_item_values(trial, i);
    }
  }

  // Clean up RNG
  PutRNGstate();

  // Convert to data frame and return
  DataFrame df(result_list);
  return df;
}
