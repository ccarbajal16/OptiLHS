# Shortlist candidate cells by environmental similarity and field constraints.
process_inaccessible_sites <- function(inaccessible_sites, raster_data,
                                       buffer_distance = 250,
                                       similarity_threshold = 0.90,
                                       categorical_vars = NULL,
                                       method = "gower",
                                       select_method = "best",
                                       accessibility_mask = NULL,
                                       occupied_sites = NULL) {
  method <- match.arg(method, c("gower", "mahalanobis"))
  select_method <- match.arg(select_method, c("best", "nearest", "random"))
  if (!inherits(raster_data, "SpatRaster") || !terra::hasValues(raster_data))
    stop("raster_data must be a SpatRaster with values.", call. = FALSE)
  crs <- sf::st_crs(terra::crs(raster_data))
  if (is.na(crs) || terra::is.lonlat(raster_data) ||
      !isTRUE(crs$units_gdal %in% c("metre", "meter", "m")))
    stop("Use a projected raster CRS in metres for the search radius.", call. = FALSE)
  .opti_scalar(buffer_distance, "buffer_distance", .Machine$double.eps)
  .opti_scalar(similarity_threshold, "similarity_threshold", 0, 1)
  xy <- .opti_xy(inaccessible_sites, "inaccessible_sites")
  ids <- if ("site_id" %in% names(inaccessible_sites)) as.character(inaccessible_sites$site_id) else
    as.character(seq_len(nrow(xy)))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("site_id values must be nonempty and unique.", call. = FALSE)
  covars <- names(raster_data)
  if (anyDuplicated(covars) || any(covars %in% c("x", "y", "site_id", "distance_m", "similarity", "cell")))
    stop("Raster layer names must be unique and not reserved.", call. = FALSE)
  if (!all(categorical_vars %in% covars))
    stop("categorical_vars must name raster layers.", call. = FALSE)
  categorical_vars <- union(categorical_vars, covars[as.logical(is.factor(raster_data))])
  if (method == "mahalanobis" && length(categorical_vars))
    stop("Use Gower for categorical covariates.", call. = FALSE)
  if (!is.null(accessibility_mask)) {
    if (!inherits(accessibility_mask, "SpatRaster") || terra::nlyr(accessibility_mask) != 1L ||
        !terra::hasValues(accessibility_mask) ||
        !terra::compareGeom(raster_data, accessibility_mask, stopOnError = FALSE))
      stop("accessibility_mask must be a single raster aligned to the covariates.", call. = FALSE)
  }
  excluded <- terra::cellFromXY(raster_data, xy)
  if (!is.null(occupied_sites))
    excluded <- c(excluded, terra::cellFromXY(raster_data, .opti_xy(occupied_sites, "occupied_sites")))
  empty <- data.frame(site_id = character(), x = numeric(), y = numeric(),
                      distance_m = numeric(), similarity = numeric(), cell = numeric())
  alternatives <- vector("list", nrow(xy))
  results <- vector("list", nrow(xy))
  names(results) <- ids
  status <- rep("no_candidate", nrow(xy))
  if (nrow(xy)) {
    reference <- terra::extract(raster_data, xy)
    for (i in seq_len(nrow(xy))) {
      ref <- reference[i, covars, drop = FALSE]
      if (!stats::complete.cases(ref) || any(!is.finite(unlist(ref[vapply(ref, is.numeric, logical(1))])))) {
        status[i] <- "no_reference_covariates"
        next
      }
      x <- xy[i, 1]; y <- xy[i, 2]
      box <- terra::ext(x - buffer_distance, x + buffer_distance,
                        y - buffer_distance, y + buffer_distance)
      local <- terra::crop(raster_data, box, snap = "out")
      dat <- as.data.frame(local, xy = TRUE, na.rm = TRUE)
      if (!nrow(dat)) next
      coords <- as.matrix(dat[, c("x", "y")])
      cell <- terra::cellFromXY(raster_data, coords)
      distance <- sqrt((dat$x - x)^2 + (dat$y - y)^2)
      eligible <- distance <= buffer_distance & !cell %in% excluded &
        Reduce(`&`, lapply(dat[covars], function(a) if (is.numeric(a)) is.finite(a) else !is.na(a)))
      if (!is.null(accessibility_mask)) {
        access <- terra::extract(accessibility_mask, coords)[[1L]]
        eligible <- eligible & !is.na(access) & access == 1
      }
      if (!any(eligible)) next
      d <- .opti_environmental_distance(dat[eligible, covars, drop = FALSE], ref,
                                        dat[, covars, drop = FALSE], categorical_vars, method)
      score <- if (method == "gower") 1 - d else 1 / (1 + d)
      keep <- which(eligible)[which(is.finite(score) & score >= similarity_threshold)]
      if (!length(keep)) {
        status[i] <- "below_similarity_threshold"
        next
      }
      scores <- score[match(keep, which(eligible))]
      chosen <- switch(select_method,
        best = order(-scores, distance[keep], cell[keep])[1L],
        nearest = order(distance[keep], -scores, cell[keep])[1L],
        random = sample.int(length(keep), 1L))
      row <- keep[chosen]
      out <- data.frame(site_id = ids[i], x = dat$x[row], y = dat$y[row],
                        distance_m = distance[row], similarity = scores[chosen], cell = cell[row])
      out <- cbind(out, dat[row, covars, drop = FALSE])
      alternatives[[i]] <- out
      results[i] <- list(list(alternative_site = out))
      excluded <- c(excluded, cell[row])
      status[i] <- "candidate_found"
    }
  }
  found <- Filter(Negate(is.null), alternatives)
  list(results = results, alternative_sites = if (length(found)) do.call(rbind, found) else empty,
       diagnostics = data.frame(site_id = ids, x = xy[, 1], y = xy[, 2], status = status),
       success_rate = if (length(ids)) length(found) / length(ids) else 0,
       accessibility_screened = !is.null(accessibility_mask))
}

.opti_xy <- function(x, label) {
  if (!is.data.frame(x) || !all(c("x", "y") %in% names(x)) ||
      !all(vapply(x[c("x", "y")], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(x[c("x", "y")]))))
    stop(label, " must have finite numeric x and y columns.", call. = FALSE)
  as.matrix(x[c("x", "y")])
}

.opti_scalar <- function(x, label, min, max = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < min || x > max || (integer && x != floor(x)))
    stop(label, " is outside the supported range.", call. = FALSE)
  invisible(x)
}

.opti_environmental_distance <- function(candidates, ref, local, categorical, method) {
  if (method == "gower") {
    contributions <- lapply(names(candidates), function(name) {
      if (name %in% categorical)
        return(as.numeric(as.character(candidates[[name]]) != as.character(ref[[name]])))
      x <- local[[name]]
      scale <- diff(range(c(x[is.finite(x)], ref[[name]])))
      if (scale <= 0) return(NULL)
      pmin(abs(candidates[[name]] - ref[[name]]) / scale, 1)
    })
    contributions <- Filter(Negate(is.null), contributions)
    if (!length(contributions)) return(rep(0, nrow(candidates)))
    return(Reduce(`+`, contributions) / length(contributions))
  }
  mat <- rbind(as.matrix(ref), as.matrix(local))
  mat <- mat[apply(mat, 1L, function(z) all(is.finite(z))), , drop = FALSE]
  sd <- apply(mat, 2L, stats::sd)
  use <- is.finite(sd) & sd > 0
  if (!any(use)) return(rep(0, nrow(candidates)))
  standardized <- sweep(mat[, use, drop = FALSE], 2L, sd[use], "/")
  covariance <- stats::cov(standardized) + diag(1e-6, sum(use))
  centered <- sweep(as.matrix(candidates)[, use, drop = FALSE], 2L, as.numeric(unlist(ref[1L, use, drop = FALSE])), "-")
  centered <- sweep(centered, 2L, sd[use], "/")
  sqrt(stats::mahalanobis(centered, rep(0, sum(use)), covariance))
}
