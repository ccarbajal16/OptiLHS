utils::globalVariables(c("sample_size", "mean_kl", "sd_kl", "relative_improvement"))

#' Calculate KL divergence between sample and population distributions
#'
#' @param population_data,sample_data Nonempty data frames with matching
#'   numeric covariates. Values must be finite and samples must be within
#'   the population support.
#' @param n_bins Number of equal-width population bins.
#' @return Mean marginal histogram divergence in nats, in the direction
#'   sample to population. Constant covariates are not used.
#' @keywords internal
calculate_kl_divergence <- function(population_data, sample_data, n_bins = 25) {
  check_kl_integer(n_bins, "n_bins", 2)
  pop <- validate_kl_population(population_data)
  if (!is.data.frame(sample_data) || !nrow(sample_data) ||
      anyDuplicated(names(sample_data)) ||
      !all(names(pop) %in% names(sample_data))) {
    stop("sample_data must contain the population covariates", call. = FALSE)
  }
  scores <- vapply(names(pop), function(nm) {
    x <- pop[[nm]]
    y <- sample_data[[nm]]
    bounds <- range(x)
    if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y)) ||
        any(y < bounds[1] | y > bounds[2])) {
      stop("Sample values must be finite and within population support: ", nm,
           call. = FALSE)
    }
    breaks <- unique(seq(bounds[1], bounds[2], length.out = n_bins + 1))
    if (any(!is.finite(breaks)) || length(breaks) < 2L) {
      stop("Could not construct finite histogram breaks: ", nm, call. = FALSE)
    }
    count <- function(z) tabulate(
      findInterval(z, breaks, rightmost.closed = TRUE),
      nbins = length(breaks) - 1L
    )
    p <- count(x) / length(x)
    q <- count(y) / length(y)
    used <- q > 0
    if (any(p[used] == 0)) {
      stop("Sample occupies an empty population histogram bin: ", nm,
           call. = FALSE)
    }
    max(0, sum(q[used] * log(q[used] / p[used])))
  }, numeric(1))
  mean(scores)
}

check_kl_integer <- function(x, name, lower = 1) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < lower || x >= .Machine$integer.max) {
    stop(name, " must be a whole number >= ", lower, call. = FALSE)
  }
}

validate_kl_population <- function(data) {
  if (!is.data.frame(data) || !nrow(data) || !ncol(data) ||
      anyDuplicated(names(data)) || any(!nzchar(names(data))) ||
      !all(vapply(data, function(x) is.numeric(x) && is.null(dim(x)) &&
                    all(is.finite(x)), logical(1)))) {
    stop("population_data must contain named, finite numeric covariates only",
         call. = FALSE)
  }
  active <- vapply(data, function(x) min(x) < max(x), logical(1))
  if (!any(active)) stop("At least one covariate must vary", call. = FALSE)
  data[, active, drop = FALSE]
}

select_kl_size <- function(sizes, means, threshold, target) {
  if (any(!is.finite(means))) return(list(size = NA_integer_, status = "incomplete_runs"))
  if (!is.null(target)) {
    matched <- which(means <= target)
    if (!length(matched)) return(list(size = NA_integer_, status = "target_not_met"))
    return(list(size = sizes[matched[1]], status = "recommended"))
  }
  improvement <- means[1] - min(means)
  if (length(sizes) < 2L || improvement <= sqrt(.Machine$double.eps)) {
    return(list(size = NA_integer_, status = "no_observed_improvement"))
  }
  gain <- (means[1] - means) / improvement
  list(size = sizes[which(gain >= threshold)[1]], status = "recommended",
       gain = gain)
}

#' Compare Sample Sizes Using Marginal KL Divergence
#'
#' @param population_data Data frame of finite numeric covariates only.
#' @param min_samples,max_samples Inclusive sample size bounds.
#' @param step_size Step between sizes; the upper bound is also tested.
#' @param n_replicates Conditioned Latin hypercube runs per size.
#' @param n_bins Number of equal-width population bins.
#' @param probability_threshold Fraction of best observed improvement required
#'   relative to the smallest tested size. Despite its historical name,
#'   this is not a probability.
#' @param seed Optional nonnegative integer random seed.
#' @param kl_target Optional maximum mean KL divergence in nats. When set,
#'   this replaces the relative threshold.
#' @param iter Number of iterations per cLHS run.
#' @return A list of replicate and summary results, recommendation and status,
#'   and plots. No fitted model is used.
#' @details The smallest tested size meeting the criterion is returned.
#'   Marginal histograms do not measure joint or spatial representation.
#'   The result depends on the grid, bins and replicates and is not an
#'   inferential confidence statement or a global optimum.
#' @export
optimize_sample_size <- function(population_data, min_samples = 10,
                                 max_samples = 500, step_size = 10,
                                 n_replicates = 10, n_bins = 25,
                                 probability_threshold = 0.95, seed = NULL,
                                 kl_target = NULL, iter = 10000) {
  pop <- validate_kl_population(population_data)
  check_kl_integer(min_samples, "min_samples", 2)
  check_kl_integer(max_samples, "max_samples", min_samples)
  check_kl_integer(step_size, "step_size")
  check_kl_integer(n_replicates, "n_replicates")
  check_kl_integer(n_bins, "n_bins", 2)
  check_kl_integer(iter, "iter")
  if (max_samples > nrow(pop)) stop("max_samples exceeds population rows", call. = FALSE)
  if (!is.numeric(probability_threshold) || length(probability_threshold) != 1L ||
      !is.finite(probability_threshold) || probability_threshold <= 0 ||
      probability_threshold > 1) {
    stop("probability_threshold must be in (0, 1]", call. = FALSE)
  }
  if (!is.null(kl_target) &&
      (!is.numeric(kl_target) || length(kl_target) != 1L ||
       !is.finite(kl_target) || kl_target < 0)) {
    stop("kl_target must be a finite nonnegative number", call. = FALSE)
  }
  if (!is.null(seed)) {
    check_kl_integer(seed, "seed", 0)
    return(withr::with_seed(seed, optimize_sample_size(
      population_data, min_samples, max_samples, step_size,
      n_replicates, n_bins, probability_threshold, seed = NULL,
      kl_target = kl_target, iter = iter
    )))
  }

  sizes <- unique(as.integer(c(seq(min_samples, max_samples, by = step_size), max_samples)))
  raw <- data.frame(sample_size = rep(sizes, each = n_replicates),
                    replicate = rep(seq_len(n_replicates), times = length(sizes)),
                    kl_divergence = NA_real_, error = NA_character_)
  for (i in seq_len(nrow(raw))) {
    n <- raw$sample_size[i]
    score <- tryCatch({
      idx <- if (n == nrow(pop)) seq_len(n) else {
        clhs::clhs(pop, size = n, iter = iter, simple = TRUE, progress = FALSE)
      }
      if (!is.numeric(idx) || length(idx) != n || any(!is.finite(idx)) ||
          any(idx != floor(idx) | idx < 1 | idx > nrow(pop)) || anyDuplicated(idx)) {
        stop("cLHS did not return the requested number of distinct valid rows")
      }
      calculate_kl_divergence(pop, pop[idx, , drop = FALSE], n_bins)
    }, error = identity)
    if (inherits(score, "error")) raw$error[i] <- conditionMessage(score)
    else raw$kl_divergence[i] <- score
  }

  groups <- split(raw$kl_divergence, raw$sample_size)
  counts <- vapply(groups, function(x) sum(is.finite(x)), integer(1))
  means <- vapply(groups, function(x) if (all(is.finite(x))) mean(x) else NA_real_,
                  numeric(1))
  sds <- vapply(groups, function(x) if (all(is.finite(x))) stats::sd(x) else NA_real_,
                numeric(1))
  summary <- data.frame(sample_size = sizes, mean_kl = unname(means),
                        sd_kl = unname(sds), n_success = unname(counts))
  decision <- select_kl_size(sizes, summary$mean_kl, probability_threshold, kl_target)
  summary$relative_improvement <- if (is.null(decision$gain)) NA_real_ else decision$gain
  p <- ggplot2::ggplot(summary[is.finite(summary$mean_kl), , drop = FALSE],
                       ggplot2::aes(x = sample_size, y = mean_kl)) +
    ggplot2::geom_point() +
    ggplot2::labs(x = "Sample size", y = "Mean marginal KL divergence (nats)") +
    ggplot2::theme_minimal()
  bars <- summary[is.finite(summary$sd_kl), , drop = FALSE]
  if (nrow(bars)) p <- p + ggplot2::geom_errorbar(
    data = bars, ggplot2::aes(ymin = pmax(0, mean_kl - sd_kl), ymax = mean_kl + sd_kl),
    width = step_size / 2
  )
  if (!is.null(kl_target)) p <- p + ggplot2::geom_hline(yintercept = kl_target, linetype = 2)
  gain_plot <- if (!is.null(decision$gain)) {
    ggplot2::ggplot(summary, ggplot2::aes(x = sample_size, y = relative_improvement)) +
      ggplot2::geom_point() + ggplot2::geom_line() +
      ggplot2::geom_hline(yintercept = probability_threshold, linetype = 2) +
      ggplot2::labs(x = "Sample size", y = "Fraction of best observed improvement") +
      ggplot2::theme_minimal()
  } else NULL
  list(raw_results = raw, summary_results = summary, fitted_model = NULL,
       fitted_curve = NULL, optimal_sample_size = decision$size,
       plot_kl = p, plot_cdf = gain_plot, status = decision$status,
       criterion = if (is.null(kl_target)) "relative_improvement" else "absolute_kl",
       threshold = if (is.null(kl_target)) probability_threshold else kl_target)
}
