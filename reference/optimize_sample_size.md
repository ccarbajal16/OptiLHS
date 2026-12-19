# Compare Sample Sizes Using Marginal KL Divergence

Runs conditioned Latin hypercube sampling at each tested size and
compares the average of sample-to-population marginal histogram
divergences.

## Usage

``` r
optimize_sample_size(
  population_data, min_samples = 10, max_samples = 500, step_size = 10,
  n_replicates = 10, n_bins = 25, probability_threshold = 0.95,
  seed = NULL, kl_target = NULL, iter = 10000
)
```

## Arguments

- population_data:

  Data frame of finite numeric covariates only. Constant columns are
  ignored; at least one column must vary.

- min_samples,max_samples:

  Inclusive size bounds, between 2 and the number of population rows.

- step_size:

  Step between tested sizes; the upper bound is also tested.

- n_replicates:

  Number of conditioned Latin hypercube runs per size.

- n_bins:

  Number of equal-width population bins.

- probability_threshold:

  Fraction of the best observed reduction in mean KL relative to the
  smallest tested size, in (0, 1\]. The historical argument name does
  not indicate a probability.

- seed:

  Optional nonnegative integer seed. The prior random-number state is
  restored after a seeded run.

- kl_target:

  Optional nonnegative maximum mean KL in nats; replaces the relative
  threshold when supplied.

- iter:

  Number of iterations per conditioned Latin hypercube run.

## Details

The recommendation is the smallest tested size meeting the selected
criterion. The relative threshold compares against the best reduction
observed within the tested range, not a theoretical distribution. No
recommendation is made if any run fails, if the absolute target is not
reached, or if there is no improvement for the relative criterion.
Failed runs are retained with their error messages.

This is a grid-based diagnostic, not an estimate of probability, spatial
or joint covariate representation, or a guarantee of a global optimum.
The results depend on the covariates, binning, replicates, and tested
sizes. Standard deviations describe variation across replicates.

## Value

A list with `raw_results`, `summary_results`, `optimal_sample_size`
(integer or `NA`), `status`, `criterion`, `threshold`, and `plot_kl`.
For backwards compatibility `plot_cdf` contains the relative improvement
plot when available, while `fitted_curve` and `fitted_model` are `NULL`.
