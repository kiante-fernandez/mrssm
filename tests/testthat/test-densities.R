# Set seed for reproducibility
set.seed(2025)

# Helper function to generate item values
gen_item_values <- function(n = 4) {
  set.seed(2025 + n)  # Ensure different but reproducible values
  runif(n)
}

test_that("dSCOIA and dSCODA handle different sequence lengths", {
  # Use decreasing item values to ensure longer sequences are less likely
  item_values1 <- c(0.9, 0.7, 0.5, 0.3)

  # Test both model density functions
  for (densityFn in list(dSCOIA, dSCODA)) {
    fn_name <- ifelse(identical(densityFn, dSCOIA), "dSCOIA", "dSCODA")

    # Extra parameter for dSCODA
    extra_params <- if(fn_name == "dSCODA") list(tau = 10) else list()

    # Single choice
    dens1 <- do.call(densityFn, c(list(rt = c(0.5), choice = c(0), item_values = item_values1), extra_params))
    expect_type(dens1, "double")
    expect_true(dens1 > 0)

    # Two choices
    dens2 <- do.call(densityFn, c(list(rt = c(0.3, 0.7), choice = c(0, 2), item_values = item_values1), extra_params))
    expect_type(dens2, "double")
    expect_true(dens2 > 0)

    # Three choices
    dens3 <- do.call(densityFn, c(list(rt = c(0.2, 0.4, 0.6), choice = c(1, 0, 3), item_values = item_values1), extra_params))
    expect_type(dens3, "double")
    expect_true(dens3 > 0)
  }
})

test_that("dSCOIA and dSCODA handle edge cases properly", {
  # Set seed for reproducibility
  set.seed(42)
  item_values <- gen_item_values()
  t0_val <- 0.2  # Default t0 value

  for (densityFn in list(dSCOIA, dSCODA)) {
    fn_name <- ifelse(identical(densityFn, dSCOIA), "dSCOIA", "dSCODA")

    # Extra parameter for dSCODA
    extra_params <- if(fn_name == "dSCODA") list(tau = 10) else list()

    # Very short but valid RTs (above t0)
    dens_short <- do.call(
      densityFn,
      c(list(rt = c(t0_val + 0.01, t0_val + 0.02, t0_val + 0.03),
             choice = c(0, 1, 2), item_values = item_values),
        extra_params)
    )
    expect_type(dens_short, "double")
    expect_true(dens_short > 0)

    # Very long RTs
    dens_long <- do.call(
      densityFn,
      c(list(rt = c(5, 10, 15), choice = c(0, 1, 2),
             item_values = item_values),
        extra_params)
    )
    expect_type(dens_long, "double")
    expect_true(dens_long > 0)

    # Mixed RTs
    dens_mixed <- do.call(
      densityFn,
      c(list(rt = c(t0_val + 0.05, 2, 10), choice = c(0, 1, 2),
             item_values = item_values),
        extra_params)
    )
    expect_type(dens_mixed, "double")
    expect_true(dens_mixed > 0)

    # Extreme choice indices
    large_item_set <- gen_item_values(10)  # Ensure 10 items
    dens_extreme <- do.call(
      densityFn,
      c(list(rt = c(0.3, 0.5, 0.8), choice = c(8, 9, 7),
             item_values = large_item_set),
        extra_params)
    )
    expect_type(dens_extreme, "double")
    expect_true(dens_extreme > 0)

    # Invalid choice sequence (duplicate choices)
    expect_warning(
      dens_identical <- do.call(
        densityFn,
        c(list(rt = c(0.3, 0.5, 0.7), choice = c(1, 1, 1),
               item_values = item_values),
          extra_params)
      ),
      "Invalid choice sequence: contains duplicates"
    )
    expect_equal(dens_identical, 0)  # Should return 0 for invalid choices
  }
})

test_that("dSCOIA responds correctly to parameter variations", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  # Base case
  dens_base <- dSCOIA(rt = rt, choice = choice, item_values = item_values)

  # Drift rate (v) variations
  dens_small_v <- dSCOIA(rt = rt, choice = choice, item_values = item_values, v = 0.1)
  dens_large_v <- dSCOIA(rt = rt, choice = choice, item_values = item_values, v = 5)

  # Threshold variations
  dens_small_thresh <- dSCOIA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 0.1)
  dens_large_thresh <- dSCOIA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 5)

  # Non-decision time (t0) variations
  dens_small_t0 <- dSCOIA(rt = rt, choice = choice, item_values = item_values, t0 = 0.01)
  dens_large_t0 <- dSCOIA(rt = rt, choice = choice, item_values = item_values, t0 = 0.5)

  # Noise parameter (s) variations
  dens_small_s <- dSCOIA(rt = rt, choice = choice, item_values = item_values, s = 0.1)
  dens_large_s <- dSCOIA(rt = rt, choice = choice, item_values = item_values, s = 2)

  # Verify all return valid values
  expect_true(all(sapply(list(dens_base, dens_small_v, dens_large_v,
                              dens_small_thresh, dens_large_thresh,
                              dens_small_t0, dens_large_t0,
                              dens_small_s, dens_large_s),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dSCODA responds correctly to parameter variations", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  # Base case
  dens_base <- dSCODA(rt = rt, choice = choice, item_values = item_values)

  # Drift rate (v) variations
  dens_small_v <- dSCODA(rt = rt, choice = choice, item_values = item_values, v = 0.1)
  dens_large_v <- dSCODA(rt = rt, choice = choice, item_values = item_values, v = 5)

  # Threshold variations
  dens_small_thresh <- dSCODA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 0.1)
  dens_large_thresh <- dSCODA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 5)

  # Non-decision time (t0) variations
  dens_small_t0 <- dSCODA(rt = rt, choice = choice, item_values = item_values, t0 = 0.01)
  dens_large_t0 <- dSCODA(rt = rt, choice = choice, item_values = item_values, t0 = 0.5)

  # Noise parameter (s) variations
  dens_small_s <- dSCODA(rt = rt, choice = choice, item_values = item_values, s = 0.1)
  dens_large_s <- dSCODA(rt = rt, choice = choice, item_values = item_values, s = 2)

  # Tau parameter variations (unique to SCODA)
  dens_small_tau <- dSCODA(rt = rt, choice = choice, item_values = item_values, tau = 1)
  dens_large_tau <- dSCODA(rt = rt, choice = choice, item_values = item_values, tau = 50)

  # Verify all return valid values
  expect_true(all(sapply(list(dens_base, dens_small_v, dens_large_v,
                              dens_small_thresh, dens_large_thresh,
                              dens_small_t0, dens_large_t0,
                              dens_small_s, dens_large_s,
                              dens_small_tau, dens_large_tau),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dSCOIA and dSCODA work with different temperature values", {
  for (densityFn in list(dSCOIA, dSCODA)) {
    fn_name <- ifelse(identical(densityFn, dSCOIA), "dSCOIA", "dSCODA")

    set.seed(42)
    item_values <- gen_item_values()
    rt <- c(0.3, 0.5, 0.8)
    choice <- c(2, 1, 0)

    # Extra parameter for dSCODA
    extra_params <- if(fn_name == "dSCODA") list(tau = 10) else list()

    dens_low_temp <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values, temperature = 0.01),
        extra_params)
    )

    dens_med_temp <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values, temperature = 0.5),
        extra_params)
    )

    dens_high_temp <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values, temperature = 10),
        extra_params)
    )

    # All should return valid values
    expect_true(all(sapply(list(dens_low_temp, dens_med_temp, dens_high_temp),
                           function(x) is.numeric(x) && !is.na(x))))
  }
})

test_that("dSCOIA and dSCODA log parameter works correctly", {
  for (densityFn in list(dSCOIA, dSCODA)) {
    fn_name <- ifelse(identical(densityFn, dSCOIA), "dSCOIA", "dSCODA")

    set.seed(123)
    item_values <- gen_item_values()
    rt <- c(0.3, 0.5, 0.8)
    choice <- c(0, 1, 2)

    # Extra parameter for dSCODA
    extra_params <- if(fn_name == "dSCODA") list(tau = 10) else list()

    # Use the same seed for both calls
    set.seed(123)
    dens <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values),
        extra_params)
    )

    set.seed(123)
    log_dens <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values, log = TRUE),
        extra_params)
    )

    # Check that log parameter works
    expect_equal(log_dens, log(dens), tolerance = 1e-6)
  }
})

test_that("dSCOIA and dSCODA output is deterministic with fixed seed", {
  for (densityFn in list(dSCOIA, dSCODA)) {
    fn_name <- ifelse(identical(densityFn, dSCOIA), "dSCOIA", "dSCODA")

    item_values <- gen_item_values()
    rt <- c(0.3, 0.5, 0.8)
    choice <- c(0, 1, 2)

    # Extra parameter for dSCODA
    extra_params <- if(fn_name == "dSCODA") list(tau = 10) else list()

    # Run with same seed
    set.seed(123)
    dens1 <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values),
        extra_params)
    )

    set.seed(123)
    dens2 <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values),
        extra_params)
    )

    # Should produce exactly the same result
    expect_equal(dens1, dens2)

    # Different seeds should produce different results
    set.seed(456)
    dens3 <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values),
        extra_params)
    )

    # Results should be different but not by orders of magnitude
    expect_false(isTRUE(all.equal(dens1, dens3, tolerance = 1e-10)))
    expect_true(abs(log10(dens1) - log10(dens3)) < 2)
  }
})

test_that("dSCOIA and dSCODA handle multiple n_sim values", {
  for (densityFn in list(dSCOIA, dSCODA)) {
    fn_name <- ifelse(identical(densityFn, dSCOIA), "dSCOIA", "dSCODA")

    set.seed(42)
    item_values <- gen_item_values()
    rt <- c(0.3, 0.5, 0.8)
    choice <- c(0, 1, 2)

    # Extra parameter for dSCODA
    extra_params <- if(fn_name == "dSCODA") list(tau = 10) else list()

    # Try different n_sim values
    dens_small <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values, n_sim = 100),
        extra_params)
    )

    dens_large <- do.call(
      densityFn,
      c(list(rt = rt, choice = choice, item_values = item_values, n_sim = 5000),
        extra_params)
    )

    # Both should return valid densities
    expect_true(is.numeric(dens_small) && !is.na(dens_small))
    expect_true(is.numeric(dens_large) && !is.na(dens_large))
  }
})

test_that("dSCODA responds to different tau values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different tau values
  dens_low_tau <- dSCODA(rt = rt, choice = choice, item_values = item_values, tau = 1)
  dens_mid_tau <- dSCODA(rt = rt, choice = choice, item_values = item_values, tau = 10)
  dens_high_tau <- dSCODA(rt = rt, choice = choice, item_values = item_values, tau = 50)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_tau, dens_mid_tau, dens_high_tau),
                         function(x) is.numeric(x) && !is.na(x))))

  # Different tau values should produce different densities
  # Results might be similar but should still differ
  expect_false(isTRUE(all.equal(dens_low_tau, dens_high_tau, tolerance = 1e-10)))
})

# Tests for Parallel Carry Over with Independent Accumulation (PCOIA)
test_that("dPCOIA handles different sequence lengths", {
  # Use decreasing item values to ensure longer sequences are less likely
  item_values1 <- c(0.9, 0.7, 0.5, 0.3)

  # Single choice
  dens1 <- dPCOIA(rt = c(0.5), choice = c(0), item_values = item_values1)
  expect_type(dens1, "double")
  expect_true(dens1 > 0)

  # Two choices
  dens2 <- dPCOIA(rt = c(0.3, 0.7), choice = c(0, 2), item_values = item_values1)
  expect_type(dens2, "double")
  expect_true(dens2 > 0)

  # Three choices
  dens3 <- dPCOIA(rt = c(0.2, 0.4, 0.6), choice = c(1, 0, 3), item_values = item_values1)
  expect_type(dens3, "double")
  expect_true(dens3 > 0)
})

test_that("dPCOIA handles edge cases properly", {
  # Set seed for reproducibility
  set.seed(42)
  item_values <- gen_item_values()
  t0_val <- 0.2  # Default t0 value

  # Very short but valid RTs (above t0)
  dens_short <- dPCOIA(
    rt = c(t0_val + 0.01, t0_val + 0.02, t0_val + 0.03),
    choice = c(0, 1, 2), item_values = item_values
  )
  expect_type(dens_short, "double")
  expect_true(dens_short > 0)

  # Very long RTs
  dens_long <- dPCOIA(
    rt = c(5, 10, 15), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_long, "double")
  expect_true(dens_long > 0)

  # Mixed RTs
  dens_mixed <- dPCOIA(
    rt = c(t0_val + 0.05, 2, 10), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_mixed, "double")
  expect_true(dens_mixed > 0)

  # Extreme choice indices
  large_item_set <- gen_item_values(10)  # Ensure 10 items
  dens_extreme <- dPCOIA(
    rt = c(0.3, 0.5, 0.8), choice = c(8, 9, 7),
    item_values = large_item_set
  )
  expect_type(dens_extreme, "double")
  expect_true(dens_extreme > 0)

  # Invalid choice sequence (duplicate choices)
  expect_warning(
    dens_identical <- dPCOIA(
      rt = c(0.3, 0.5, 0.7), choice = c(1, 1, 1),
      item_values = item_values
    ),
    "Invalid choice sequence: contains duplicates"
  )
  expect_equal(dens_identical, 0)  # Should return 0 for invalid choices
})

test_that("dPCOIA responds correctly to parameter variations", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  # Base case
  dens_base <- dPCOIA(rt = rt, choice = choice, item_values = item_values)

  # Drift rate (v) variations
  dens_small_v <- dPCOIA(rt = rt, choice = choice, item_values = item_values, v = 0.1)
  dens_large_v <- dPCOIA(rt = rt, choice = choice, item_values = item_values, v = 5)

  # Threshold variations
  dens_small_thresh <- dPCOIA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 0.1)
  dens_large_thresh <- dPCOIA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 5)

  # Non-decision time (t0) variations
  dens_small_t0 <- dPCOIA(rt = rt, choice = choice, item_values = item_values, t0 = 0.01)
  dens_large_t0 <- dPCOIA(rt = rt, choice = choice, item_values = item_values, t0 = 0.5)

  # Noise parameter (s) variations
  dens_small_s <- dPCOIA(rt = rt, choice = choice, item_values = item_values, s = 0.1)
  dens_large_s <- dPCOIA(rt = rt, choice = choice, item_values = item_values, s = 2)

  # Verify all return valid values
  expect_true(all(sapply(list(dens_base, dens_small_v, dens_large_v,
                              dens_small_thresh, dens_large_thresh,
                              dens_small_t0, dens_large_t0,
                              dens_small_s, dens_large_s),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPCOIA works with different temperature values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  dens_low_temp <- dPCOIA(rt = rt, choice = choice, item_values = item_values, temperature = 0.01)
  dens_med_temp <- dPCOIA(rt = rt, choice = choice, item_values = item_values, temperature = 0.5)
  dens_high_temp <- dPCOIA(rt = rt, choice = choice, item_values = item_values, temperature = 10)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_temp, dens_med_temp, dens_high_temp),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPCOIA log parameter works correctly", {
  set.seed(123)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Use the same seed for both calls
  set.seed(123)
  dens <- dPCOIA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  log_dens <- dPCOIA(rt = rt, choice = choice, item_values = item_values, log = TRUE)

  # Check that log parameter works
  expect_equal(log_dens, log(dens), tolerance = 1e-6)
})

test_that("dPCOIA output is deterministic with fixed seed", {
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Run with same seed
  set.seed(123)
  dens1 <- dPCOIA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  dens2 <- dPCOIA(rt = rt, choice = choice, item_values = item_values)

  # Should produce exactly the same result
  expect_equal(dens1, dens2)

  # Different seeds should produce different results
  set.seed(456)
  dens3 <- dPCOIA(rt = rt, choice = choice, item_values = item_values)

  # Results should be different but not by orders of magnitude
  expect_false(isTRUE(all.equal(dens1, dens3, tolerance = 1e-10)))
  expect_true(abs(log10(dens1) - log10(dens3)) < 2)
})

test_that("dPCOIA handles multiple n_sim values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different n_sim values
  dens_small <- dPCOIA(rt = rt, choice = choice, item_values = item_values, n_sim = 100)
  dens_large <- dPCOIA(rt = rt, choice = choice, item_values = item_values, n_sim = 5000)

  # Both should return valid densities
  expect_true(is.numeric(dens_small) && !is.na(dens_small))
  expect_true(is.numeric(dens_large) && !is.na(dens_large))
})

# Tests for Parallel Carry Over with Dependent Accumulation (PCODA)
test_that("dPCODA handles different sequence lengths", {
  # Use decreasing item values to ensure longer sequences are less likely
  item_values1 <- c(0.9, 0.7, 0.5, 0.3)

  # Single choice
  dens1 <- dPCODA(rt = c(0.5), choice = c(0), item_values = item_values1)
  expect_type(dens1, "double")
  expect_true(dens1 > 0)

  # Two choices
  dens2 <- dPCODA(rt = c(0.3, 0.7), choice = c(0, 2), item_values = item_values1)
  expect_type(dens2, "double")
  expect_true(dens2 > 0)

  # Three choices
  dens3 <- dPCODA(rt = c(0.2, 0.4, 0.6), choice = c(1, 0, 3), item_values = item_values1)
  expect_type(dens3, "double")
  expect_true(dens3 > 0)
})

test_that("dPCODA handles edge cases properly", {
  # Set seed for reproducibility
  set.seed(42)
  item_values <- gen_item_values()
  t0_val <- 0.2  # Default t0 value

  # Very short but valid RTs (above t0)
  dens_short <- dPCODA(
    rt = c(t0_val + 0.01, t0_val + 0.02, t0_val + 0.03),
    choice = c(0, 1, 2), item_values = item_values
  )
  expect_type(dens_short, "double")
  expect_true(dens_short > 0)

  # Very long RTs
  dens_long <- dPCODA(
    rt = c(5, 10, 15), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_long, "double")
  expect_true(dens_long > 0)

  # Mixed RTs
  dens_mixed <- dPCODA(
    rt = c(t0_val + 0.05, 2, 10), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_mixed, "double")
  expect_true(dens_mixed > 0)

  # Extreme choice indices
  large_item_set <- gen_item_values(10)  # Ensure 10 items
  dens_extreme <- dPCODA(
    rt = c(0.3, 0.5, 0.8), choice = c(8, 9, 7),
    item_values = large_item_set
  )
  expect_type(dens_extreme, "double")
  expect_true(dens_extreme > 0)

  # Invalid choice sequence (duplicate choices)
  expect_warning(
    dens_identical <- dPCODA(
      rt = c(0.3, 0.5, 0.7), choice = c(1, 1, 1),
      item_values = item_values
    ),
    "Invalid choice sequence: contains duplicates"
  )
  expect_equal(dens_identical, 0)  # Should return 0 for invalid choices
})

test_that("dPCODA responds correctly to parameter variations", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  # Base case
  dens_base <- dPCODA(rt = rt, choice = choice, item_values = item_values)

  # Drift rate (v) variations
  dens_small_v <- dPCODA(rt = rt, choice = choice, item_values = item_values, v = 0.1)
  dens_large_v <- dPCODA(rt = rt, choice = choice, item_values = item_values, v = 5)

  # Threshold variations
  dens_small_thresh <- dPCODA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 0.1)
  dens_large_thresh <- dPCODA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 5)

  # Non-decision time (t0) variations
  dens_small_t0 <- dPCODA(rt = rt, choice = choice, item_values = item_values, t0 = 0.01)
  dens_large_t0 <- dPCODA(rt = rt, choice = choice, item_values = item_values, t0 = 0.5)

  # Noise parameter (s) variations
  dens_small_s <- dPCODA(rt = rt, choice = choice, item_values = item_values, s = 0.1)
  dens_large_s <- dPCODA(rt = rt, choice = choice, item_values = item_values, s = 2)

  # Tau parameter variations (unique to dependent accumulation models)
  dens_small_tau <- dPCODA(rt = rt, choice = choice, item_values = item_values, tau = 1)
  dens_large_tau <- dPCODA(rt = rt, choice = choice, item_values = item_values, tau = 50)

  # Verify all return valid values
  expect_true(all(sapply(list(dens_base, dens_small_v, dens_large_v,
                              dens_small_thresh, dens_large_thresh,
                              dens_small_t0, dens_large_t0,
                              dens_small_s, dens_large_s,
                              dens_small_tau, dens_large_tau),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPCODA responds to different tau values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different tau values
  dens_low_tau <- dPCODA(rt = rt, choice = choice, item_values = item_values, tau = 1)
  dens_mid_tau <- dPCODA(rt = rt, choice = choice, item_values = item_values, tau = 10)
  dens_high_tau <- dPCODA(rt = rt, choice = choice, item_values = item_values, tau = 50)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_tau, dens_mid_tau, dens_high_tau),
                         function(x) is.numeric(x) && !is.na(x))))

  # Different tau values should produce different densities
  expect_false(isTRUE(all.equal(dens_low_tau, dens_high_tau, tolerance = 1e-10)))
})

test_that("dPCODA works with different temperature values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  dens_low_temp <- dPCODA(rt = rt, choice = choice, item_values = item_values, temperature = 0.01)
  dens_med_temp <- dPCODA(rt = rt, choice = choice, item_values = item_values, temperature = 0.5)
  dens_high_temp <- dPCODA(rt = rt, choice = choice, item_values = item_values, temperature = 10)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_temp, dens_med_temp, dens_high_temp),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPCODA log parameter works correctly", {
  set.seed(123)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Use the same seed for both calls
  set.seed(123)
  dens <- dPCODA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  log_dens <- dPCODA(rt = rt, choice = choice, item_values = item_values, log = TRUE)

  # Check that log parameter works
  expect_equal(log_dens, log(dens), tolerance = 1e-6)
})

test_that("dPCODA output is deterministic with fixed seed", {
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Run with same seed
  set.seed(123)
  dens1 <- dPCODA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  dens2 <- dPCODA(rt = rt, choice = choice, item_values = item_values)

  # Should produce exactly the same result
  expect_equal(dens1, dens2)

  # Different seeds should produce different results
  set.seed(456)
  dens3 <- dPCODA(rt = rt, choice = choice, item_values = item_values)

  # Results should be different but not by orders of magnitude
  expect_false(isTRUE(all.equal(dens1, dens3, tolerance = 1e-10)))
  expect_true(abs(log10(dens1) - log10(dens3)) < 2)
})

test_that("dPCODA handles multiple n_sim values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different n_sim values
  dens_small <- dPCODA(rt = rt, choice = choice, item_values = item_values, n_sim = 100)
  dens_large <- dPCODA(rt = rt, choice = choice, item_values = item_values, n_sim = 5000)

  # Both should return valid densities
  expect_true(is.numeric(dens_small) && !is.na(dens_small))
  expect_true(is.numeric(dens_large) && !is.na(dens_large))
})

# Tests for Parallel Start Over with Independent Accumulation (PSOIA)
test_that("dPSOIA handles different sequence lengths", {
  # Use decreasing item values to ensure longer sequences are less likely
  item_values1 <- c(0.9, 0.7, 0.5, 0.3)

  # Single choice
  dens1 <- dPSOIA(rt = c(0.5), choice = c(0), item_values = item_values1)
  expect_type(dens1, "double")
  expect_true(dens1 > 0)

  # Two choices
  dens2 <- dPSOIA(rt = c(0.3, 0.7), choice = c(0, 2), item_values = item_values1)
  expect_type(dens2, "double")
  expect_true(dens2 > 0)

  # Three choices
  dens3 <- dPSOIA(rt = c(0.2, 0.4, 0.6), choice = c(1, 0, 3), item_values = item_values1)
  expect_type(dens3, "double")
  expect_true(dens3 > 0)
})

test_that("dPSOIA handles edge cases properly", {
  # Set seed for reproducibility
  set.seed(42)
  item_values <- gen_item_values()
  t0_val <- 0.2  # Default t0 value

  # Very short but valid RTs (above t0)
  dens_short <- dPSOIA(
    rt = c(t0_val + 0.01, t0_val + 0.02, t0_val + 0.03),
    choice = c(0, 1, 2), item_values = item_values
  )
  expect_type(dens_short, "double")
  expect_true(dens_short > 0)

  # Very long RTs
  dens_long <- dPSOIA(
    rt = c(5, 10, 15), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_long, "double")
  expect_true(dens_long > 0)

  # Mixed RTs
  dens_mixed <- dPSOIA(
    rt = c(t0_val + 0.05, 2, 10), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_mixed, "double")
  expect_true(dens_mixed > 0)

  # Extreme choice indices
  large_item_set <- gen_item_values(10)  # Ensure 10 items
  dens_extreme <- dPSOIA(
    rt = c(0.3, 0.5, 0.8), choice = c(8, 9, 7),
    item_values = large_item_set
  )
  expect_type(dens_extreme, "double")
  expect_true(dens_extreme > 0)

  # Invalid choice sequence (duplicate choices)
  expect_warning(
    dens_identical <- dPSOIA(
      rt = c(0.3, 0.5, 0.7), choice = c(1, 1, 1),
      item_values = item_values
    ),
    "Invalid choice sequence: contains duplicates"
  )
  expect_equal(dens_identical, 0)  # Should return 0 for invalid choices
})

test_that("dPSOIA responds correctly to parameter variations", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  # Base case
  dens_base <- dPSOIA(rt = rt, choice = choice, item_values = item_values)

  # Drift rate (v) variations
  dens_small_v <- dPSOIA(rt = rt, choice = choice, item_values = item_values, v = 0.1)
  dens_large_v <- dPSOIA(rt = rt, choice = choice, item_values = item_values, v = 5)

  # Threshold variations
  dens_small_thresh <- dPSOIA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 0.1)
  dens_large_thresh <- dPSOIA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 5)

  # Non-decision time (t0) variations
  dens_small_t0 <- dPSOIA(rt = rt, choice = choice, item_values = item_values, t0 = 0.01)
  dens_large_t0 <- dPSOIA(rt = rt, choice = choice, item_values = item_values, t0 = 0.5)

  # Noise parameter (s) variations
  dens_small_s <- dPSOIA(rt = rt, choice = choice, item_values = item_values, s = 0.1)
  dens_large_s <- dPSOIA(rt = rt, choice = choice, item_values = item_values, s = 2)

  # Verify all return valid values
  expect_true(all(sapply(list(dens_base, dens_small_v, dens_large_v,
                              dens_small_thresh, dens_large_thresh,
                              dens_small_t0, dens_large_t0,
                              dens_small_s, dens_large_s),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPSOIA works with different temperature values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  dens_low_temp <- dPSOIA(rt = rt, choice = choice, item_values = item_values, temperature = 0.01)
  dens_med_temp <- dPSOIA(rt = rt, choice = choice, item_values = item_values, temperature = 0.5)
  dens_high_temp <- dPSOIA(rt = rt, choice = choice, item_values = item_values, temperature = 10)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_temp, dens_med_temp, dens_high_temp),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPSOIA log parameter works correctly", {
  set.seed(123)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Use the same seed for both calls
  set.seed(123)
  dens <- dPSOIA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  log_dens <- dPSOIA(rt = rt, choice = choice, item_values = item_values, log = TRUE)

  # Check that log parameter works
  expect_equal(log_dens, log(dens), tolerance = 1e-6)
})

test_that("dPSOIA output is deterministic with fixed seed", {
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Run with same seed
  set.seed(123)
  dens1 <- dPSOIA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  dens2 <- dPSOIA(rt = rt, choice = choice, item_values = item_values)

  # Should produce exactly the same result
  expect_equal(dens1, dens2)

  # Different seeds should produce different results
  set.seed(456)
  dens3 <- dPSOIA(rt = rt, choice = choice, item_values = item_values)

  # Results should be different but not by orders of magnitude
  expect_false(isTRUE(all.equal(dens1, dens3, tolerance = 1e-10)))
  expect_true(abs(log10(dens1) - log10(dens3)) < 2)
})

test_that("dPSOIA handles multiple n_sim values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different n_sim values
  dens_small <- dPSOIA(rt = rt, choice = choice, item_values = item_values, n_sim = 100)
  dens_large <- dPSOIA(rt = rt, choice = choice, item_values = item_values, n_sim = 5000)

  # Both should return valid densities
  expect_true(is.numeric(dens_small) && !is.na(dens_small))
  expect_true(is.numeric(dens_large) && !is.na(dens_large))
})

# Tests for Parallel Start Over with Dependent Accumulation (PSODA)
test_that("dPSODA handles different sequence lengths", {
  # Use decreasing item values to ensure longer sequences are less likely
  item_values1 <- c(0.9, 0.7, 0.5, 0.3)

  # Single choice
  dens1 <- dPSODA(rt = c(0.5), choice = c(0), item_values = item_values1)
  expect_type(dens1, "double")
  expect_true(dens1 > 0)

  # Two choices
  dens2 <- dPSODA(rt = c(0.3, 0.7), choice = c(0, 2), item_values = item_values1)
  expect_type(dens2, "double")
  expect_true(dens2 > 0)

  # Three choices
  dens3 <- dPSODA(rt = c(0.2, 0.4, 0.6), choice = c(1, 0, 3), item_values = item_values1)
  expect_type(dens3, "double")
  expect_true(dens3 > 0)
})

test_that("dPSODA handles edge cases properly", {
  # Set seed for reproducibility
  set.seed(42)
  item_values <- gen_item_values()
  t0_val <- 0.2  # Default t0 value

  # Very short but valid RTs (above t0)
  dens_short <- dPSODA(
    rt = c(t0_val + 0.01, t0_val + 0.02, t0_val + 0.03),
    choice = c(0, 1, 2), item_values = item_values
  )
  expect_type(dens_short, "double")
  expect_true(dens_short > 0)

  # Very long RTs
  dens_long <- dPSODA(
    rt = c(5, 10, 15), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_long, "double")
  expect_true(dens_long > 0)

  # Mixed RTs
  dens_mixed <- dPSODA(
    rt = c(t0_val + 0.05, 2, 10), choice = c(0, 1, 2),
    item_values = item_values
  )
  expect_type(dens_mixed, "double")
  expect_true(dens_mixed > 0)

  # Extreme choice indices
  large_item_set <- gen_item_values(10)  # Ensure 10 items
  dens_extreme <- dPSODA(
    rt = c(0.3, 0.5, 0.8), choice = c(8, 9, 7),
    item_values = large_item_set
  )
  expect_type(dens_extreme, "double")
  expect_true(dens_extreme > 0)

  # Invalid choice sequence (duplicate choices)
  expect_warning(
    dens_identical <- dPSODA(
      rt = c(0.3, 0.5, 0.7), choice = c(1, 1, 1),
      item_values = item_values
    ),
    "Invalid choice sequence: contains duplicates"
  )
  expect_equal(dens_identical, 0)  # Should return 0 for invalid choices
})

test_that("dPSODA responds correctly to parameter variations", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  # Base case
  dens_base <- dPSODA(rt = rt, choice = choice, item_values = item_values)

  # Drift rate (v) variations
  dens_small_v <- dPSODA(rt = rt, choice = choice, item_values = item_values, v = 0.1)
  dens_large_v <- dPSODA(rt = rt, choice = choice, item_values = item_values, v = 5)

  # Threshold variations
  dens_small_thresh <- dPSODA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 0.1)
  dens_large_thresh <- dPSODA(rt = rt, choice = choice, item_values = item_values,
                              threshold = 5)

  # Non-decision time (t0) variations
  dens_small_t0 <- dPSODA(rt = rt, choice = choice, item_values = item_values, t0 = 0.01)
  dens_large_t0 <- dPSODA(rt = rt, choice = choice, item_values = item_values, t0 = 0.5)

  # Noise parameter (s) variations
  dens_small_s <- dPSODA(rt = rt, choice = choice, item_values = item_values, s = 0.1)
  dens_large_s <- dPSODA(rt = rt, choice = choice, item_values = item_values, s = 2)

  # Tau parameter variations (unique to dependent accumulation models)
  dens_small_tau <- dPSODA(rt = rt, choice = choice, item_values = item_values, tau = 1)
  dens_large_tau <- dPSODA(rt = rt, choice = choice, item_values = item_values, tau = 50)

  # Verify all return valid values
  expect_true(all(sapply(list(dens_base, dens_small_v, dens_large_v,
                              dens_small_thresh, dens_large_thresh,
                              dens_small_t0, dens_large_t0,
                              dens_small_s, dens_large_s,
                              dens_small_tau, dens_large_tau),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPSODA responds to different tau values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different tau values
  dens_low_tau <- dPSODA(rt = rt, choice = choice, item_values = item_values, tau = 1)
  dens_mid_tau <- dPSODA(rt = rt, choice = choice, item_values = item_values, tau = 10)
  dens_high_tau <- dPSODA(rt = rt, choice = choice, item_values = item_values, tau = 50)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_tau, dens_mid_tau, dens_high_tau),
                         function(x) is.numeric(x) && !is.na(x))))

  # Different tau values should produce different densities
  expect_false(isTRUE(all.equal(dens_low_tau, dens_high_tau, tolerance = 1e-10)))
})

test_that("dPSODA works with different temperature values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  dens_low_temp <- dPSODA(rt = rt, choice = choice, item_values = item_values, temperature = 0.01)
  dens_med_temp <- dPSODA(rt = rt, choice = choice, item_values = item_values, temperature = 0.5)
  dens_high_temp <- dPSODA(rt = rt, choice = choice, item_values = item_values, temperature = 10)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_temp, dens_med_temp, dens_high_temp),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dPSODA log parameter works correctly", {
  set.seed(123)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Use the same seed for both calls
  set.seed(123)
  dens <- dPSODA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  log_dens <- dPSODA(rt = rt, choice = choice, item_values = item_values, log = TRUE)

  # Check that log parameter works
  expect_equal(log_dens, log(dens), tolerance = 1e-6)
})

test_that("dPSODA output is deterministic with fixed seed", {
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Run with same seed
  set.seed(123)
  dens1 <- dPSODA(rt = rt, choice = choice, item_values = item_values)

  set.seed(123)
  dens2 <- dPSODA(rt = rt, choice = choice, item_values = item_values)

  # Should produce exactly the same result
  expect_equal(dens1, dens2)

  # Different seeds should produce different results
  set.seed(456)
  dens3 <- dPSODA(rt = rt, choice = choice, item_values = item_values)

  # Results should be different but not by orders of magnitude
  expect_false(isTRUE(all.equal(dens1, dens3, tolerance = 1e-10)))
  expect_true(abs(log10(dens1) - log10(dens3)) < 2)
})

test_that("dPSODA handles multiple n_sim values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different n_sim values
  dens_small <- dPSODA(rt = rt, choice = choice, item_values = item_values, n_sim = 100)
  dens_large <- dPSODA(rt = rt, choice = choice, item_values = item_values, n_sim = 5000)

  # Both should return valid densities
  expect_true(is.numeric(dens_small) && !is.na(dens_small))
  expect_true(is.numeric(dens_large) && !is.na(dens_large))
})
