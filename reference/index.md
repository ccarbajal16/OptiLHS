# Package index

## Plan the survey

Compare sample sizes and generate an initial conditioned Latin hypercube
design.

- [`optimize_sample_size()`](optimize_sample_size.md) : Compare Sample
  Sizes Using Marginal KL Divergence
- [`simple_clhs_sampling()`](simple_clhs_sampling.md) : Simple cLHS
  sampling

## Handle inaccessible sites

Screen replacement candidates using distance, covariates, and optional
access information.

- [`process_inaccessible_sites()`](process_inaccessible_sites.md) : Find
  Candidate Replacements for Inaccessible Sampling Sites

## Compare designs with Random Forest

Evaluate a known raster target, not a soil property measured in the
field.

- [`rf_optimize_sampling()`](rf_optimize_sampling.md) : Compare cLHS and
  Random Forest Designs for a Raster Target

## Open the interface

- [`launch_optilhs_app()`](launch_optilhs_app.md) : Launch OptiLHS
  Optimization Shiny App

## Internal functions

- [`calculate_kl_divergence()`](calculate_kl_divergence.md) : Calculate
  Marginal Histogram KL Divergence
