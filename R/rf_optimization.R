# Select complete raster cells with cLHS and optionally improve prediction of
# one user-selected raster covariate using a Random Forest.
.opti_covariates <- function(covariates) {
  if (!inherits(covariates, "SpatRaster") || !terra::hasValues(covariates))
    stop("covariates must be a SpatRaster with values.", call. = FALSE)
  if (anyDuplicated(names(covariates)) || any(names(covariates) %in% c("x", "y")))
    stop("Give raster layers unique names other than x and y.", call. = FALSE)
  dat <- as.data.frame(covariates, xy = TRUE, na.rm = TRUE)
  dat <- dat[Reduce(`&`, lapply(dat, function(z) {
    if (is.numeric(z)) is.finite(z) else !is.na(z)
  })), , drop = FALSE]
  if (!nrow(dat)) stop("No complete raster cells are available.", call. = FALSE)
  dat
}

.opti_predictors <- function(dat) {
  for (nm in names(dat)) if (is.character(dat[[nm]])) dat[[nm]] <- factor(dat[[nm]])
  dat
}

.opti_clhs_indices <- function(dat, n) {
  if (n == nrow(dat)) return(seq_len(n))
  dat <- .opti_predictors(dat)
  keep <- vapply(dat, function(z) length(unique(z)) > 1L, logical(1))
  if (!any(keep)) stop("At least one varying covariate is required for cLHS.", call. = FALSE)
  clhs::clhs(dat[, keep, drop = FALSE], size = n, simple = TRUE, progress = FALSE)
}

.opti_optional_seed <- function(seed, fun) {
  if (is.null(seed)) return(fun())
  .opti_scalar(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
  withr::with_seed(seed, fun())
}

simple_clhs_sampling <- function(covariates, n_samples, seed = NULL) {
  dat <- .opti_covariates(covariates)
  .opti_scalar(n_samples, "n_samples", 1, nrow(dat), integer = TRUE)
  idx <- .opti_optional_seed(seed, function() .opti_clhs_indices(dat[-c(1L, 2L)], n_samples))
  dat[idx, , drop = FALSE]
}

rf_optimize_sampling <- function(covariates, n_samples, n_iterations = 100L,
                                 seed = NULL, target_variable = NULL,
                                 n_holdout = NULL, ntree = 100L) {
  dat <- .opti_covariates(covariates)
  features <- dat[-c(1L, 2L)]
  if (!is.character(target_variable) || length(target_variable) != 1L ||
      is.na(target_variable) || !target_variable %in% names(features))
    stop("Choose a continuous raster layer as target_variable.", call. = FALSE)
  y <- features[[target_variable]]
  if (!is.numeric(y) || length(unique(y)) < 6L)
    stop("The target raster must have at least six distinct numeric values.", call. = FALSE)
  x <- .opti_predictors(features[setdiff(names(features), target_variable)])
  x <- x[vapply(x, function(z) length(unique(z)) > 1L, logical(1))]
  if (!length(x)) stop("At least one varying predictor layer is required.", call. = FALSE)
  if (any(vapply(x, function(z) is.factor(z) && nlevels(z) > 53L, logical(1))))
    stop("Random Forest supports at most 53 categories per predictor.", call. = FALSE)
  .opti_scalar(n_samples, "n_samples", 6, nrow(dat) - 5L, integer = TRUE)
  .opti_scalar(n_iterations, "n_iterations", 0, 10000, integer = TRUE)
  .opti_scalar(ntree, "ntree", 1, 2000, integer = TRUE)
  if (is.null(n_holdout)) n_holdout <- min(200L, floor((nrow(dat) - n_samples - 1L) / 2),
                                           max(2L, floor(0.15 * nrow(dat))))
  .opti_scalar(n_holdout, "n_holdout", 2, floor((nrow(dat) - n_samples - 1L) / 2),
               integer = TRUE)
  .opti_optional_seed(seed, function() {
    holdout <- sample.int(nrow(dat), 2L * n_holdout)
    tune <- holdout[seq_len(n_holdout)]
    audit <- holdout[-seq_len(n_holdout)]
    pool <- setdiff(seq_len(nrow(dat)), holdout)
    initial <- pool[.opti_clhs_indices(x[pool, , drop = FALSE], n_samples)]
    # Use a fixed model seed across candidate comparisons. The final evaluation
    # cells are not used in the search.
    model_seed <- sample.int(.Machine$integer.max, 1L)
    score <- function(train, eval) {
      if (length(unique(y[train])) < 6L) return(Inf)
      model <- withr::with_seed(model_seed, randomForest::randomForest(
        x = x[train, , drop = FALSE], y = y[train], ntree = ntree))
      pred <- stats::predict(model, x[eval, , drop = FALSE])
      mean((y[eval] - pred)^2)
    }
    initial_loss <- score(initial, tune)
    if (!is.finite(initial_loss))
      stop("The initial cLHS sample has too few distinct target values. Try a larger sample.",
           call. = FALSE)
    current <- best <- initial
    current_loss <- best_loss <- initial_loss
    scale <- max(initial_loss, .Machine$double.eps)
    for (i in seq_len(n_iterations)) {
      candidate <- current
      remaining <- setdiff(pool, current)
      candidate[sample.int(n_samples, 1L)] <- remaining[sample.int(length(remaining), 1L)]
      candidate_loss <- score(candidate, tune)
      difference <- candidate_loss - current_loss
      temperature <- scale * 0.95^(i - 1L)
      if (is.finite(candidate_loss) && (difference <= 0 ||
          (temperature > 0 && stats::runif(1L) < exp(-difference / temperature)))) {
        current <- candidate
        current_loss <- candidate_loss
        if (candidate_loss < best_loss) {
          best <- candidate
          best_loss <- candidate_loss
        }
      }
    }
    initial_mse <- score(initial, audit)
    final_mse <- score(best, audit)
    list(initial_samples = dat[initial, , drop = FALSE],
         optimized_samples = dat[best, , drop = FALSE],
         initial_mse = initial_mse, final_mse = final_mse,
         improvement = if (initial_mse > 0) 100 * (1 - final_mse / initial_mse) else NA_real_,
         target_variable = target_variable, n_holdout = n_holdout,
         tuning_mse = c(initial = initial_loss, optimized = best_loss),
         tuning_sites = dat[tune, c("x", "y"), drop = FALSE],
         evaluation_sites = dat[audit, c("x", "y"), drop = FALSE])
  })
}
