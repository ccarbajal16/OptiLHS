test_that("KL uses normalized shared population bins", {
  pop <- data.frame(a = c(0, 0, 1, 1), b = rep(7, 4))
  expect_equal(calculate_kl_divergence(pop, pop, 2), 0)
  expect_equal(calculate_kl_divergence(pop, pop[1:2, ], 2), log(2))
  expect_error(calculate_kl_divergence(pop, data.frame(a = 2), 2), "support")
  expect_error(calculate_kl_divergence(pop, data.frame(a = 0.4), 4), "empty")
  expect_error(calculate_kl_divergence(pop, data.frame(a = NA_real_), 2), "finite")
})

test_that("grid selection does not interpolate or invent a recommendation", {
  sizes <- c(3L, 6L, 8L, 10L)
  means <- c(0.5, 0.2, 0.3, 0.1)
  expect_identical(select_kl_size(sizes, means, 0.7, NULL)$size, 6L)
  expect_identical(select_kl_size(sizes, means, 1, NULL)$size, 10L)
  expect_identical(select_kl_size(sizes, means, 1, 0.25)$size, 6L)
  expect_identical(select_kl_size(sizes, means, 1, 0)$status, "target_not_met")
  expect_identical(select_kl_size(sizes, c(means[-4], NA_real_), 1, NULL)$status,
                   "incomplete_runs")
  expect_true(is.na(select_kl_size(sizes, rep(0, 4), 1, NULL)$size))
})

test_that("public sample-size search is seeded and includes the actual upper bound", {
  pop <- data.frame(a = seq_len(21), b = (seq_len(21) - 10)^2)
  set.seed(5)
  before <- .Random.seed
  run <- function() optimize_sample_size(
    pop, min_samples = 4, max_samples = 21, step_size = 8, n_replicates = 2,
    n_bins = 5, seed = 41, kl_target = 0, iter = 30
  )
  first <- run()
  expect_identical(.Random.seed, before)
  expect_identical(first$raw_results, run()$raw_results)
  expect_identical(first$summary_results$sample_size, c(4L, 12L, 20L, 21L))
  expect_true(all(first$summary_results$n_success == 2))
  expect_identical(first$status, "recommended")
  expect_true(first$optimal_sample_size %in% first$summary_results$sample_size)
  expect_equal(utils::tail(first$summary_results$mean_kl, 1), 0)
  expect_error(optimize_sample_size(pop, max_samples = 23), "population rows")
  expect_error(optimize_sample_size(pop, n_replicates = 0), "n_replicates")
  expect_error(optimize_sample_size(pop, min_samples = 0), "min_samples")
  expect_error(optimize_sample_size(pop, max_samples = 21, probability_threshold = NA),
               "probability_threshold")
})
