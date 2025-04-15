
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mrssm: Multi-Response Sequential Sampling Models in R

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

## Overview

The `mrssm` package implements 16 different sequential sampling models
for understanding how people make decisions when selecting multiple
items from a set of alternatives. Based on the work by Fernandez,
Callaway, Karmarkar, & Krajbich (2025), this package simulates various
decision strategies that people might use when making multiple
selections.

The models vary along four key dimensions: - **Sequential
vs. Parallel**: Whether items are considered one-by-one or
simultaneously - **Carry Over vs. Start Over**: Whether evidence
accumulation continues or resets between selections - **Independent
vs. Dependent**: Whether evidence for one item affects evidence for
others - **Acceptance vs. Rejection**: Whether decisions are framed as
selecting or eliminating items

## Installation

``` r
# Install development version from GitHub
devtools::install_github("kiante-fernandez/mrssm")
```

## Basic Usage

### Simple Simulation

``` r
library(mrssm)

# Generate a simulation using the Sequential Carry Over Independent Acceptance model
result <- rSCOIA(
  n = 5,           # 5 trials
  item_values = c(0.2, 0.4, 0.6, 0.8) # Values for 4 items
)

# View results
print(result)
```

### Specifying Different Models

The package implements 16 different models, which you can call directly:

``` r
# Sequential, Carry Over, Independent, Acceptance model
result_SCOIA <- rSCOIA(n = 10, item_values = c(0.2, 0.4, 0.6, 0.8))

# Parallel, Start Over, Dependent, Rejection model
result_PSODR <- rPSODR(n = 10, item_values = c(0.2, 0.4, 0.6, 0.8))

# And 14 others - see documentation for details
```

## Model Overview

The 16 implemented models are:

| Model | Process    | Evidence   | Accumulation | Framing    |
|-------|------------|------------|--------------|------------|
| SCOIA | Sequential | Carry Over | Independent  | Acceptance |
| SCOIR | Sequential | Carry Over | Independent  | Rejection  |
| SCODA | Sequential | Carry Over | Dependent    | Acceptance |
| SCODR | Sequential | Carry Over | Dependent    | Rejection  |
| SSOIA | Sequential | Start Over | Independent  | Acceptance |
| SSOIR | Sequential | Start Over | Independent  | Rejection  |
| SSODA | Sequential | Start Over | Dependent    | Acceptance |
| SSODR | Sequential | Start Over | Dependent    | Rejection  |
| PCOIA | Parallel   | Carry Over | Independent  | Acceptance |
| PCOIR | Parallel   | Carry Over | Independent  | Rejection  |
| PCODA | Parallel   | Carry Over | Dependent    | Acceptance |
| PCODR | Parallel   | Carry Over | Dependent    | Rejection  |
| PSOIA | Parallel   | Start Over | Independent  | Acceptance |
| PSOIR | Parallel   | Start Over | Independent  | Rejection  |
| PSODA | Parallel   | Start Over | Dependent    | Acceptance |
| PSODR | Parallel   | Start Over | Dependent    | Rejection  |

## Function Parameters

Each model function accepts the following parameters:

- `n`: Number of trials to simulate (default: 1)
- `item_values`: Numeric vector of values/utilities for each item (if
  NULL, random values are generated)
- `k`: Number of items to select (default: 3)
- `v`: Drift rate scaling (default: 1)
- `threshold`: Evidence threshold for selection (default: 1)
- `t0`: Non-decision time (default: 0.2)
- `s`: Noise parameter for evidence accumulation (default: 0.1)
- `dt`: Time step for simulation (default: 0.01)
- `max_time`: Maximum simulation time (default: 1000)

Additional parameters may be available for specific models - see
individual function documentation.

## Output Structure

Each function returns a data frame with n rows (one per trial)
containing:

- `choice_1, choice_2, ..., choice_k`: The indices of the selected items
  (0-indexed)
- `rt_1, rt_2, ..., rt_k`: The reaction times for each selection
- `item_value_0, item_value_1, ...`: The values of each item used in the
  simulation

If a timeout occurs before all k selections are made, choice and rt
values will be NA.

## Reference

Fernandez, K.A., Callaway, F., Karmarkar, U.R., & Krajbich, I. (2024).
Multi-Response Decision Making: Moving Beyond Single Alternative
Selection in Value-Based Settings. \[Publication details forthcoming\]

## License

This package is released under the MIT License.
