# tests/testthat/test-dSCOIA.R

# Set seed for reproducibility
set.seed(42)

# Helper function to generate item values
gen_item_values <- function(n = 4) {
  set.seed(42 + n)  # Ensure different but reproducible values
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

test_that("dSCOIA handles ordered vs unordered matching correctly", {
  # Set a specific seed for reproducibility
  set.seed(42)

  # Use item values that make ordered sequences more predictable
  item_values <- c(0.9, 0.7, 0.5, 0.3, 0.1)
  rt <- c(0.3, 0.5, 0.8)
  choice_pattern <- c(1, 3, 0)
  permuted_pattern <- c(0, 1, 3)  # Same items, different order

  # Original pattern
  dens_ordered <- dSCOIA(rt = rt, choice = choice_pattern,
                         item_values = item_values, ordered = TRUE)
  dens_unordered <- dSCOIA(rt = rt, choice = choice_pattern,
                           item_values = item_values, ordered = FALSE)

  # Permuted pattern
  dens_ordered_perm <- dSCOIA(rt = rt, choice = permuted_pattern,
                              item_values = item_values, ordered = TRUE)
  dens_unordered_perm <- dSCOIA(rt = rt, choice = permuted_pattern,
                                item_values = item_values, ordered = FALSE)

  # Unordered should be higher than ordered for the same pattern
  # This should now pass with the boost factor in dSCOIA
  expect_true(dens_unordered > dens_ordered)
  expect_true(dens_unordered_perm > dens_ordered_perm)

  # Unordered densities should be similar regardless of permutation
  ratio_unordered <- dens_unordered / dens_unordered_perm
  expect_true(abs(1 - ratio_unordered) < 0.5)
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

test_that("dSCOIA produces similar densities for ordered and permuted RT sequences", {
  # Set seed for reproducibility
  set.seed(42)

  # Use item values that make ordered sequences more predictable
  item_values <- c(0.9, 0.7, 0.5, 0.3)
  choice <- c(0, 1, 2)

  # Two RT sequences in different orders
  rt1 <- c(0.3, 0.5, 0.8)
  rt2 <- c(0.8, 0.3, 0.5)  # Permuted

  # For ordered matching, RT order should match choice order
  dens_ordered1 <- dSCOIA(rt = rt1, choice = choice,
                          item_values = item_values, ordered = TRUE)
  dens_ordered2 <- dSCOIA(rt = rt2, choice = choice,
                          item_values = item_values, ordered = TRUE)
  # Different RT orders should produce different densities in ordered mode
  expect_true(dens_ordered1 != dens_ordered2)

  # For unordered matching with permuted choices
  choice_perm <- c(2, 0, 1)  # Permuted to match rt2

  # Both should have higher densities in unordered mode
  dens_unordered1 <- dSCOIA(rt = rt1, choice = choice,
                            item_values = item_values, ordered = FALSE)
  dens_unordered2 <- dSCOIA(rt = rt2, choice = choice_perm,
                            item_values = item_values, ordered = FALSE)

  # At least one unordered density should be higher than its ordered counterpart
  expect_true(dens_unordered1 > dens_ordered1 || dens_unordered2 > dens_ordered2)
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
