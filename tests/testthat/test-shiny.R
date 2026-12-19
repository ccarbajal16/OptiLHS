test_that("installed Shiny server runs the published replacement workflow", {
  for (pkg in c("DT", "dplyr", "leaflet", "plotly", "shinydashboard", "shinyWidgets", "zip")) {
    skip_if_not_installed(pkg)
  }
  app <- system.file("shiny-app", package = "OptiLHS")
  expect_true(file.exists(file.path(app, "app.R")))
  impl <- new.env(parent = asNamespace("shiny"))
  impl$process_inaccessible_sites <- OptiLHS::process_inaccessible_sites
  # The app sources this exact server with the exported package implementation.
  sys.source(file.path(app, "logic.R"), envir = impl)
  r <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 50,
                   ymin = 0, ymax = 10, crs = "EPSG:32718")
  r <- terra::setValues(r, c(0, 8, 0, 0, 0))
  filename <- tempfile(fileext = ".tif")
  mask <- tempfile(fileext = ".tif")
  locations <- tempfile(fileext = ".csv")
  on.exit(unlink(c(filename, mask, locations)))
  terra::writeRaster(r, filename)
  terra::writeRaster(terra::setValues(r, c(0, 1, 1, 0, 0)), mask)
  utils::write.csv(data.frame(site_id = "first", x = 5, y = 5), locations,
                   row.names = FALSE)
  shiny::testServer(impl$server, {
    session$setInputs(raster_files = data.frame(datapath = filename, name = "signal.tif"))
    session$setInputs(inaccessible_csv = data.frame(datapath = locations),
                      access_mask = data.frame(datapath = mask),
                      buffer_distance = 30, similarity_threshold = 0.9,
                      distance_method = "gower", selection_method = "best")
    session$setInputs(run_module3 = 1L)
    expect_identical(values$alternative_results$diagnostics$status, "candidate_found")
    expect_equal(values$alternative_results$alternative_sites$x, 25)
    expect_true(values$alternative_results$accessibility_screened)
  })
})
