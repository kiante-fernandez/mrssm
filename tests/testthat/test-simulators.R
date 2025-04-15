test_that("rSCOIA returns correct structure with default parameters", {
  set.seed(123)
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
})

test_that("rSCOIA works with different k values", {
  set.seed(456)
  result_k1 <- rSCOIA(item_values = c(0.2, 0.4, 0.6, 0.8), k = 1)
  result_k2 <- rSCOIA(item_values = c(0.2, 0.4, 0.6, 0.8), k = 2)

  # Check k=1 result
  expect_equal(ncol(result_k1), 6)  # 1 choice + 1 RT + 4 item values
  expect_equal(colnames(result_k1)[1:2], c("choice_1", "rt_1"))

  # Check k=2 result
  expect_equal(ncol(result_k2), 8)  # 2 choices + 2 RTs + 4 item values
  expect_equal(colnames(result_k2)[1:4], c("choice_1", "choice_2", "rt_1", "rt_2"))
})

test_that("rSCOIA generates random values when none provided", {
  set.seed(789)
  # Capture the warning to check its message
  expect_warning(result <- rSCOIA(), "Item values not provided")

  # Check that item values were generated
  expect_equal(length(grep("item_value_", colnames(result))), 4)

  # Check values are within expected range
  item_values <- as.numeric(result[, grep("item_value_", colnames(result))])
  expect_true(all(item_values >= 0.01 & item_values <= 1.0))
})

test_that("rSCOIA errors when k exceeds number of items", {
  expect_error(rSCOIA(item_values = c(0.2, 0.4), k = 3),
               "Cannot select 3 items from a set of 2 items")
})

test_that("rSCOIA maintains 0-indexing for choices", {
  set.seed(101)
  # Use high drift rate to ensure consistent choices
  result <- rSCOIA(item_values = c(0.1, 0.9, 0.3), v = 10)

  # With these values and seed, item 1 (index 0) should usually be selected first
  choices <- as.numeric(result[, grep("choice_", colnames(result))])
  # Check all choices are valid indices (0, 1, or 2)
  expect_true(all(choices %in% c(0, 1, 2)))
})

test_that("rSCOIA handles timeout correctly", {
  set.seed(202)
  # Very low drift rate and high threshold to force timeout
  result <- rSCOIA(item_values = c(0.1, 0.1, 0.1), v = 0.01,
                   threshold = 100, max_time = 10)

  # Check that choices and RTs are NA
  expect_true(all(is.na(result[, grep("choice_", colnames(result))])))
  expect_true(all(is.na(result[, grep("^rt_", colnames(result))])))

  # Check that item values are still present
  expect_false(any(is.na(result[, grep("item_value_", colnames(result))])))
})

test_that("rSCOIA applies non-decision time correctly", {
  set.seed(303)
  # Use distinct t0 value to test
  result <- rSCOIA(item_values = c(0.9, 0.1), k = 1, t0 = 0.5)

  # RT should be greater than t0
  expect_gt(result$rt_1, 0.5)
})

test_that("rSCOIA works with edge case parameters", {
  # Test with very small values - specify k=2 since we only have 2 items
  set.seed(404)
  expect_no_error(rSCOIA(item_values = c(0.01, 0.01), k = 2, s = 0.01, dt = 0.001))

  # Test with very large values - specify k=2 since we only have 2 items
  set.seed(505)
  expect_no_error(rSCOIA(item_values = c(0.99, 0.99), k = 2, threshold = 10, max_time = 10000))
})
