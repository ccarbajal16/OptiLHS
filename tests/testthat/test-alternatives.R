test_that("alternatives apply similarity, radius, masks and occupied cells", {
  raster <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 50,
                        ymin = 0, ymax = 10, crs = "EPSG:32718")
  covs <- terra::setValues(raster, c(0, 9, 0, 0, 0))
  names(covs) <- "signal"
  original <- data.frame(x = 5, y = 5, site_id = "S01")
  m <- terra::setValues(raster, c(1, 1, 1, 0, 1))
  alt <- process_inaccessible_sites(original, covs, 25, 0.9, accessibility_mask = m)
  expect_identical(alt$diagnostics$status, "candidate_found")
  expect_equal(alt$alternative_sites$x, 25)
  expect_equal(alt$alternative_sites$distance_m, 20)
  expect_equal(alt$alternative_sites$similarity, 1)
  expect_true(alt$accessibility_screened)
  empty <- process_inaccessible_sites(original, covs, 25, 0.9,
    accessibility_mask = m, occupied_sites = data.frame(x = 25, y = 5))
  expect_equal(nrow(empty$alternative_sites), 0)
  expect_identical(empty$diagnostics$status, "below_similarity_threshold")
  expect_equal(empty$success_rate, 0)
})

test_that("replacement IDs are stable and cells are not reused", {
  r <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 40,
                   ymin = 0, ymax = 10, crs = "EPSG:32718")
  covs <- terra::setValues(r, rep(1, 4))
  names(covs) <- "signal"
  original <- data.frame(x = c(5, 15), y = c(5, 5), site_id = c("one", "two"))
  result <- process_inaccessible_sites(original, covs, 40)
  expect_identical(result$alternative_sites$site_id, c("one", "two"))
  expect_equal(result$alternative_sites$x, c(25, 35))
  expect_false(result$accessibility_screened)
  expect_error(process_inaccessible_sites(original, covs, 40, accessibility_mask = r),
               "aligned")
  terra::crs(covs) <- "EPSG:4326"
  expect_error(process_inaccessible_sites(original, covs, 40), "projected")
})

test_that("Gower handles categories and Mahalanobis remains finite for collinear layers", {
  d <- OptiLHS:::.opti_environmental_distance
  env <- data.frame(slope = c(0, 4, 8), cover = c("crop", "forest", "crop"))
  expect_equal(d(env[-1, ], env[1, ], env, "cover", "gower"), c(0.75, 0.5))
  numeric_env <- data.frame(slope = c(0, 4, 8), grade = c(0, 8, 16))
  mahal <- d(numeric_env, numeric_env[1, ], numeric_env, NULL, "mahalanobis")
  expect_true(all(is.finite(mahal)))
  expect_equal(mahal[1], 0)
  expect_true(mahal[3] > mahal[2])
})
