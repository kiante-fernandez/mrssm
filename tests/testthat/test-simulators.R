test_that("Simulators return correct structure with default parameters", {
  set.seed(123)
  # Test SCOIA
  result <- rSCOIA(item_values = c(0.2, 0.4, 0.6, 0.8))
  # Check return structure
  expect_s3_class(result, "data.frame")
  expect_equal(ncol(result), 10)  # 3 choices + 3 RTs + 4 item values
  expect_equal(nrow(result), 1)
  # Check column names
  expected_cols <- c("choice_1", "choice_2", "choice_3",
                     "rt_1", "rt_2", "rt_3",
                     "item_value_0", "item_value_1", "item_value_2", "item_value_3")
  expect_equal(colnames(result), expected_cols)
  # Check item values are preserved
  expect_equal(result$item_value_0, 0.2)
  expect_equal(result$item_value_1, 0.4)
  expect_equal(result$item_value_2, 0.6)
  expect_equal(result$item_value_3, 0.8)

  # Test SCODA
  set.seed(123)
  result <- rSCODA(item_values = c(0.2, 0.4, 0.6, 0.8))
  # Check return structure
  expect_s3_class(result, "data.frame")
  expect_equal(ncol(result), 10)  # 3 choices + 3 RTs + 4 item values
  expect_equal(nrow(result), 1)
  # Check column names
  expect_equal(colnames(result), expected_cols)
  # Check item values are preserved
  expect_equal(result$item_value_0, 0.2)
  expect_equal(result$item_value_1, 0.4)
  expect_equal(result$item_value_2, 0.6)
  expect_equal(result$item_value_3, 0.8)
})

test_that("Simulators work with different k values", {
  # Test SCOIA
  set.seed(456)
  result_k1 <- rSCOIA(item_values = c(0.2, 0.4, 0.6, 0.8), k = 1)
  result_k2 <- rSCOIA(item_values = c(0.2, 0.4, 0.6, 0.8), k = 2)
  # Check k=1 result
  expect_equal(ncol(result_k1), 6)  # 1 choice + 1 RT + 4 item values
  expect_equal(colnames(result_k1)[1:2], c("choice_1", "rt_1"))
  # Check k=2 result
  expect_equal(ncol(result_k2), 8)  # 2 choices + 2 RTs + 4 item values
  expect_equal(colnames(result_k2)[1:4], c("choice_1", "choice_2", "rt_1", "rt_2"))

  # Test SCODA
  set.seed(456)
  result_k1 <- rSCODA(item_values = c(0.2, 0.4, 0.6, 0.8), k = 1)
  result_k2 <- rSCODA(item_values = c(0.2, 0.4, 0.6, 0.8), k = 2)
  # Check k=1 result
  expect_equal(ncol(result_k1), 6)  # 1 choice + 1 RT + 4 item values
  expect_equal(colnames(result_k1)[1:2], c("choice_1", "rt_1"))
  # Check k=2 result
  expect_equal(ncol(result_k2), 8)  # 2 choices + 2 RTs + 4 item values
  expect_equal(colnames(result_k2)[1:4], c("choice_1", "choice_2", "rt_1", "rt_2"))
})

test_that("Simulators generate random values when none provided", {
  # Test SCOIA
  set.seed(789)
  expect_warning(result <- rSCOIA(), "Item values not provided")
  # Check that item values were generated
  expect_equal(length(grep("item_value_", colnames(result))), 4)
  # Check values are within expected range
  item_values <- as.numeric(result[, grep("item_value_", colnames(result))])
  expect_true(all(item_values >= 0.01 & item_values <= 1.0))

  # Test SCODA
  set.seed(789)
  expect_warning(result <- rSCODA(), "Item values not provided")
  # Check that item values were generated
  expect_equal(length(grep("item_value_", colnames(result))), 4)
  # Check values are within expected range
  item_values <- as.numeric(result[, grep("item_value_", colnames(result))])
  expect_true(all(item_values >= 0.01 & item_values <= 1.0))
})

test_that("Simulators error when k exceeds number of items", {
  # Test SCOIA
  expect_error(rSCOIA(item_values = c(0.2, 0.4), k = 3),
               "Cannot select 3 items from a set of 2 items")

  # Test SCODA
  expect_error(rSCODA(item_values = c(0.2, 0.4), k = 3),
               "Cannot select 3 items from a set of 2 items")
})

test_that("Simulators maintain 0-indexing for choices", {
  # Test SCOIA
  set.seed(101)
  result <- rSCOIA(item_values = c(0.1, 0.9, 0.3), v = 10)
  # Check all choices are valid indices (0, 1, or 2)
  choices <- as.numeric(result[, grep("choice_", colnames(result))])
  expect_true(all(choices %in% c(0, 1, 2)))

  # Test SCODA
  set.seed(101)
  result <- rSCODA(item_values = c(0.1, 0.9, 0.3), v = 10)
  # Check all choices are valid indices (0, 1, or 2)
  choices <- as.numeric(result[, grep("choice_", colnames(result))])
  expect_true(all(choices %in% c(0, 1, 2)))
})

test_that("Simulators handle timeout correctly", {
  # Test SCOIA
  set.seed(202)
  result <- rSCOIA(item_values = c(0.1, 0.1, 0.1), v = 0.01,
                   threshold = 100, max_time = 10)
  # Check that choices and RTs are NA
  expect_true(all(is.na(result[, grep("choice_", colnames(result))])))
  expect_true(all(is.na(result[, grep("^rt_", colnames(result))])))
  # Check that item values are still present
  expect_false(any(is.na(result[, grep("item_value_", colnames(result))])))

  # Test SCODA
  set.seed(202)
  result <- rSCODA(item_values = c(0.1, 0.1, 0.1), v = 0.01,
                   threshold = 100, max_time = 10, tau = 10)
  # Check that choices and RTs are NA
  expect_true(all(is.na(result[, grep("choice_", colnames(result))])))
  expect_true(all(is.na(result[, grep("^rt_", colnames(result))])))
  # Check that item values are still present
  expect_false(any(is.na(result[, grep("item_value_", colnames(result))])))
})

test_that("Simulators apply non-decision time correctly", {
  # Test SCOIA
  set.seed(303)
  result <- rSCOIA(item_values = c(0.9, 0.1), k = 1, t0 = 0.5)
  # RT should be greater than t0
  expect_gt(result$rt_1, 0.5)

  # Test SCODA
  set.seed(303)
  result <- rSCODA(item_values = c(0.9, 0.1), k = 1, t0 = 0.5)
  # RT should be greater than t0
  expect_gt(result$rt_1, 0.5)
})

test_that("Simulators work with edge case parameters", {
  # Test SCOIA with very small values
  set.seed(404)
  expect_error(rSCOIA(item_values = c(0.01, 0.01), k = 2, s = 0.01, dt = 0.001), NA)

  # Test SCODA with very small values
  set.seed(404)
  expect_error(rSCODA(item_values = c(0.01, 0.01), k = 2, s = 0.01, dt = 0.001, tau = 10), NA)

  # Test SCOIA with very large values
  set.seed(505)
  expect_error(rSCOIA(item_values = c(0.99, 0.99), k = 2, threshold = 10, max_time = 10000), NA)

  # Test SCODA with very large values
  set.seed(505)
  expect_error(rSCODA(item_values = c(0.99, 0.99), k = 2, threshold = 10, max_time = 10000, tau = 10), NA)
})

test_that("rSCODA handles tau parameter correctly", {
  # Run multiple simulations and compare average RTs
  n_simulations <- 1000
  set.seed(606)

  low_tau_times <- replicate(n_simulations, {
    result <- rSCODA(item_values = c(0.2, 0.8), k = 1, tau = 1)
    result$rt_1
  })

  set.seed(606)
  high_tau_times <- replicate(n_simulations, {
    result <- rSCODA(item_values = c(0.2, 0.8), k = 1, tau = 50)
    result$rt_1
  })

  # Compare average reaction times
  expect_true(mean(high_tau_times) < mean(low_tau_times))
})

test_that("rSCODA handles tau parameter correctly", {
  n_simulations <- 500
  set.seed(606)

  # Use more extreme values to make differences clearer
  item_values <- c(0.1, 0.9)

  # Track both choices and RTs
  low_tau_data <- replicate(n_simulations, {
    result <- rSCODA(item_values = item_values, k = 1, tau = 1)
    c(choice = result$choice_1, rt = result$rt_1)
  }, simplify = FALSE)

  set.seed(606)
  high_tau_data <- replicate(n_simulations, {
    result <- rSCODA(item_values = item_values, k = 1, tau = 50)
    c(choice = result$choice_1, rt = result$rt_1)
  }, simplify = FALSE)

  # Extract choices and calculate proportion selecting higher-valued item
  low_tau_choices <- sapply(low_tau_data, function(x) x["choice"])
  high_tau_choices <- sapply(high_tau_data, function(x) x["choice"])

  # Higher tau should lead to more consistent selection of better item
  expect_true(mean(high_tau_choices == 1) > mean(low_tau_choices == 1))
})


