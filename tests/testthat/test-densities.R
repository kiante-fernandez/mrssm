# Set seed for reproducibility
set.seed(2025)

# Helper function to generate item values
gen_item_values <- function(n = 4) {
  set.seed(2025 + n)  # Ensure different but reproducible values
  runif(n)
}

test_that("dSCOIA handles different sequence lengths", {
  # Use decreasing item values to ensure longer sequences are less likely
  item_values1 <- c(0.9, 0.7, 0.5, 0.3)

  # Single choice
  dens1 <- dSCOIA(rt = c(0.5), choice = c(0), item_values = item_values1)
  expect_type(dens1, "double")
  expect_true(dens1 > 0)

  # Two choices
  dens2 <- dSCOIA(rt = c(0.3, 0.7), choice = c(0, 2), item_values = item_values1)
  expect_type(dens2, "double")
  expect_true(dens2 > 0)

  # Three choices
  dens3 <- dSCOIA(rt = c(0.2, 0.4, 0.6), choice = c(1, 0, 3), item_values = item_values1)
  expect_type(dens3, "double")
  expect_true(dens3 > 0)
})

test_that("dSCOIA handles edge cases properly", {
  # Set seed for reproducibility
  set.seed(42)
  item_values <- gen_item_values()
  t0_val <- 0.2  # Default t0 value

  # Very short but valid RTs (above t0)
  dens_short <- dSCOIA(rt = c(t0_val + 0.01, t0_val + 0.02, t0_val + 0.03),
                       choice = c(0, 1, 2), item_values = item_values)
  expect_type(dens_short, "double")
  expect_true(dens_short > 0)

  # Very long RTs
  dens_long <- dSCOIA(rt = c(5, 10, 15), choice = c(0, 1, 2),
                      item_values = item_values)
  expect_type(dens_long, "double")
  expect_true(dens_long > 0)

  # Mixed RTs
  dens_mixed <- dSCOIA(rt = c(t0_val + 0.05, 2, 10), choice = c(0, 1, 2),
                       item_values = item_values)
  expect_type(dens_mixed, "double")
  expect_true(dens_mixed > 0)

  # Extreme choice indices
  large_item_set <- gen_item_values(10)  # Ensure 10 items
  dens_extreme <- dSCOIA(rt = c(0.3, 0.5, 0.8), choice = c(8, 9, 7),
                         item_values = large_item_set)
  expect_type(dens_extreme, "double")
  expect_true(dens_extreme > 0)

  # Invalid choice sequence (duplicate choices)
  expect_warning(
    dens_identical <- dSCOIA(rt = c(0.3, 0.5, 0.7), choice = c(1, 1, 1),
                             item_values = item_values),
    "Invalid choice sequence: contains duplicates"
  )
  expect_equal(dens_identical, 0)  # Should return 0 for invalid choices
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

test_that("dSCOIA works with different temperature values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(2, 1, 0)

  dens_low_temp <- dSCOIA(rt = rt, choice = choice, item_values = item_values,
                          temperature = 0.01)
  dens_med_temp <- dSCOIA(rt = rt, choice = choice, item_values = item_values,
                          temperature = 0.5)
  dens_high_temp <- dSCOIA(rt = rt, choice = choice, item_values = item_values,
                           temperature = 10)

  # All should return valid values
  expect_true(all(sapply(list(dens_low_temp, dens_med_temp, dens_high_temp),
                         function(x) is.numeric(x) && !is.na(x))))
})

test_that("dSCOIA log parameter works correctly", {
  set.seed(123)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Use the same seed for both calls
  set.seed(123)
  dens <- dSCOIA(rt = rt, choice = choice, item_values = item_values)
  set.seed(123)
  log_dens <- dSCOIA(rt = rt, choice = choice, item_values = item_values, log = TRUE)

  # Check that log parameter works
  expect_equal(log_dens, log(dens), tolerance = 1e-6)
})

test_that("dSCOIA output is deterministic with fixed seed", {
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Run with same seed
  set.seed(123)
  dens1 <- dSCOIA(rt = rt, choice = choice, item_values = item_values)
  set.seed(123)
  dens2 <- dSCOIA(rt = rt, choice = choice, item_values = item_values)

  # Should produce exactly the same result
  expect_equal(dens1, dens2)

  # Different seeds should produce different results
  set.seed(456)
  dens3 <- dSCOIA(rt = rt, choice = choice, item_values = item_values)

  # Results should be different but not by orders of magnitude
  expect_false(isTRUE(all.equal(dens1, dens3, tolerance = 1e-10)))
  expect_true(abs(log10(dens1) - log10(dens3)) < 2)
})

test_that("dSCOIA handles multiple n_sim values", {
  set.seed(42)
  item_values <- gen_item_values()
  rt <- c(0.3, 0.5, 0.8)
  choice <- c(0, 1, 2)

  # Try different n_sim values
  dens_small <- dSCOIA(rt = rt, choice = choice, item_values = item_values, n_sim = 100)
  dens_large <- dSCOIA(rt = rt, choice = choice, item_values = item_values, n_sim = 5000)

  # Both should return valid densities
  expect_true(is.numeric(dens_small) && !is.na(dens_small))
  expect_true(is.numeric(dens_large) && !is.na(dens_large))
})
