# Compare cLHS and Random Forest Designs for a Raster Target

Starts with conditioned Latin hypercube sampling from predictor
covariates and searches for swaps that improve the prediction of one
known raster layer on a fixed set of tuning cells. Other cells are held
out for evaluation.

## Usage

``` r
rf_optimize_sampling(covariates, n_samples, n_iterations = 100L,
  seed = NULL, target_variable = NULL, n_holdout = NULL, ntree = 100L)
```

## Arguments

- covariates:

  SpatRaster of predictors and the known target.

- n_samples:

  Number of design cells (at least six).

- n_iterations:

  Number of sampling design swaps to propose.

- seed:

  Optional integer random seed.

- target_variable:

  Required name of a continuous raster layer used as the response.

- n_holdout:

  Number of cells per tuning and evaluation subset. By default, chosen
  from the available cells.

- ntree:

  Number of trees per forest.

## Details

Both designs are evaluated on the same cells, which are not used to
choose swaps. Evaluation error can increase even when tuning error
decreases. The result describes a raster-target experiment with random
holdouts. It is not a spatial validation of a measured soil property,
and it must not be interpreted as improved prediction in the field.

## Value

A list containing both designs, their evaluation mean squared errors,
percentage change (or `NA` when the initial error is zero), the target,
tuning scores, and disjoint tuning and evaluation coordinates.
