// Add this to src/density_cpp.cpp
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

// [[Rcpp::export]]
double density_sequential_model_cpp(
    NumericVector rt,
    IntegerVector choice,
    NumericVector item_values,
    DataFrame sim_data,
    double temperature = 0.2,
    bool log_result = false) {

  // Input validation
  if (choice.size() != rt.size())
    stop("Choice and RT vectors must have equal length");

  int k = choice.size();

  // Check for duplicate choices
  std::sort(choice.begin(), choice.end());
  for (int i = 1; i < choice.size(); i++) {
    if (choice[i] == choice[i-1]) {
      warning("Invalid choice sequence: contains duplicates");
      return log_result ? -INFINITY : 0.0;
    }
  }

  // Check that choices are within valid range
  for (int i = 0; i < choice.size(); i++) {
    if (choice[i] < 0 || choice[i] >= item_values.size()) {
      warning("Invalid choice sequence: index out of bounds");
      return log_result ? -INFINITY : 0.0;
    }
  }

  int n_sim = sim_data.nrows();

  // Extract choice and RT columns
  CharacterVector col_names = sim_data.names();
  std::vector<NumericVector> choice_cols(k);
  std::vector<NumericVector> rt_cols(k);

  for (int i = 0; i < k; i++) {
    std::string choice_name = "choice_" + std::to_string(i+1);
    std::string rt_name = "rt_" + std::to_string(i+1);

    // Find column indices
    int choice_idx = -1;
    int rt_idx = -1;

    for (int j = 0; j < col_names.size(); j++) {
      std::string col_name = as<std::string>(col_names[j]);
      if (col_name == choice_name) choice_idx = j;
      if (col_name == rt_name) rt_idx = j;
    }

    if (choice_idx == -1 || rt_idx == -1) {
      stop("Column not found: " + (choice_idx == -1 ? choice_name : rt_name));
    }

    choice_cols[i] = as<NumericVector>(sim_data[choice_idx]);
    rt_cols[i] = as<NumericVector>(sim_data[rt_idx]);
  }

  // Filter out invalid simulations (those with NA values)
  std::vector<bool> valid(n_sim, true);

  for (int i = 0; i < n_sim; i++) {
    for (int j = 0; j < k; j++) {
      if (NumericVector::is_na(choice_cols[j][i]) || NumericVector::is_na(rt_cols[j][i])) {
        valid[i] = false;
        break;
      }
    }
  }

  // Count valid simulations
  int n_valid = 0;
  for (int i = 0; i < n_sim; i++) {
    if (valid[i]) n_valid++;
  }

  if (n_valid < 10) {
    warning("Too few valid simulations (" + std::to_string(n_valid) + " out of " + std::to_string(n_sim) + ")");
    return log_result ? -INFINITY : 0.0;
  }

  // Extract valid simulations
  NumericMatrix valid_choices(n_valid, k);
  NumericMatrix valid_rts(n_valid, k);

  int valid_idx = 0;
  for (int i = 0; i < n_sim; i++) {
    if (valid[i]) {
      for (int j = 0; j < k; j++) {
        valid_choices(valid_idx, j) = choice_cols[j][i];
        valid_rts(valid_idx, j) = rt_cols[j][i];
      }
      valid_idx++;
    }
  }

  // Sort observed choices for comparison
  IntegerVector observed_items = clone(choice);
  std::sort(observed_items.begin(), observed_items.end());

  // Calculate similarity for each simulation
  NumericVector sim_item_similarity(n_valid);

  for (int i = 0; i < n_valid; i++) {
    // Extract and sort simulation choices
    std::vector<int> sim_choice_vec(k);
    for (int j = 0; j < k; j++) {
      sim_choice_vec[j] = valid_choices(i, j);
    }
    std::sort(sim_choice_vec.begin(), sim_choice_vec.end());

    // Count overlap using set intersection
    int overlap = 0;
    int obs_idx = 0, sim_idx = 0;

    while (obs_idx < observed_items.size() && sim_idx < sim_choice_vec.size()) {
      if (observed_items[obs_idx] == sim_choice_vec[sim_idx]) {
        overlap++;
        obs_idx++;
        sim_idx++;
      } else if (observed_items[obs_idx] < sim_choice_vec[sim_idx]) {
        obs_idx++;
      } else {
        sim_idx++;
      }
    }

    // Calculate similarity
    double similarity = static_cast<double>(overlap) / observed_items.size();
    sim_item_similarity[i] = std::pow(similarity, 2.0);  // Square to emphasize complete matches
  }

  // Apply temperature to similarity scores
  NumericVector weights(n_valid);
  for (int i = 0; i < n_valid; i++) {
    weights[i] = std::exp(sim_item_similarity[i] / temperature);
  }

  // Normalize weights
  double sum_weights = sum(weights);
  NumericVector norm_weights = weights / sum_weights;

  // Calculate probability from weighted similarity
  double choice_prob = 0.0;
  for (int i = 0; i < n_valid; i++) {
    if (sim_item_similarity[i] == 1.0) {
      choice_prob += norm_weights[i];
    }
  }

  if (std::isnan(choice_prob) || choice_prob <= 0) {
    choice_prob = 1.0 / (2.0 * n_valid);
  }

  double log_density = std::log(choice_prob);

  // For each position, calculate RT density
  for (int pos = 0; pos < k; pos++) {
    NumericVector rt_pos(n_valid);
    for (int i = 0; i < n_valid; i++) {
      rt_pos[i] = valid_rts(i, pos);
    }

    double rt_i = rt[pos];

    // Calculate weighted mean and variance for kernel bandwidth
    double w_mean = 0.0;
    for (int i = 0; i < n_valid; i++) {
      w_mean += norm_weights[i] * rt_pos[i];
    }

    double w_var = 0.0;
    for (int i = 0; i < n_valid; i++) {
      w_var += norm_weights[i] * std::pow(rt_pos[i] - w_mean, 2.0);
    }
    w_var = std::max(w_var, 1e-6);

    // Calculate bandwidth (Silverman's rule of thumb)
    double bw = 0.9 * std::sqrt(w_var) * std::pow(n_valid, -0.2);
    if (std::isnan(bw) || bw <= 0) bw = 0.1;

    // Calculate kernel density estimate at rt[i]
    double rt_dens = 0.0;
    double total_weight = 0.0;

    for (int i = 0; i < n_valid; i++) {
      double z = (rt_i - rt_pos[i]) / bw;
      double kernel = std::exp(-0.5 * z * z) / (std::sqrt(2.0 * M_PI) * bw);
      rt_dens += norm_weights[i] * kernel;
      total_weight += norm_weights[i];
    }

    if (total_weight > 0) {
      rt_dens /= total_weight;
    }

    // Fallback to normal approximation if needed
    if (rt_dens <= std::numeric_limits<double>::epsilon()) {
      double z = (rt_i - w_mean) / std::sqrt(w_var);
      rt_dens = std::exp(-0.5 * z * z) / (std::sqrt(2.0 * M_PI) * std::sqrt(w_var));
    }

    // Add to log density
    log_density += std::log(std::max(rt_dens, std::numeric_limits<double>::epsilon()));
  }

  // Return result
  return log_result ? log_density : std::exp(log_density);
}

