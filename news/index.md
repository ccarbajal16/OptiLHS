# Changelog

## OptiLHS 0.1.2 (candidate)

- Compares tested sample sizes using repeated cLHS results and an
  explicit KL criterion. Reports when no recommendation is supported.
- Adds measured environmental similarity, radius and optional
  accessibility screening to replacement-site selection. Preserves
  original IDs and reports which sites have no qualifying candidate.
- Retains Random Forest with an explicit raster target and separate
  tuning and evaluation cells. Evaluation is not field validation.
- Uses the same methods in R and Shiny.
- Aligns the package metadata with the existing MIT license.
