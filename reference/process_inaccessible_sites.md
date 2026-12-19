# Find Candidate Replacements for Inaccessible Sampling Sites

Compares candidate covariate values against the original cell within the
search radius. Each raster cell can be assigned only once; sites are
processed in input order.

## Usage

``` r
process_inaccessible_sites(inaccessible_sites, raster_data,
  buffer_distance = 250, similarity_threshold = 0.90,
  categorical_vars = NULL, method = "gower", select_method = "best",
  accessibility_mask = NULL, occupied_sites = NULL)
```

## Arguments

- inaccessible_sites:

  Data frame with numeric `x`, `y` and optional unique `site_id`, in the
  raster CRS.

- raster_data:

  SpatRaster with named environmental covariates and a projected CRS in
  metres.

- buffer_distance:

  Maximum straight-line distance in metres.

- similarity_threshold:

  Minimum score (zero to one). Scales are not interchangeable between
  metrics.

- categorical_vars:

  Names of categorical layers in addition to recognised factor layers.

- method:

  `"gower"` or `"mahalanobis"`. Gower supports categorical layers.

- select_method:

  `"best"` similarity, `"nearest"`, or `"random"` among eligible
  candidates.

- accessibility_mask:

  Optional aligned single-layer raster; only value 1 is eligible.

- occupied_sites:

  Optional data frame of other sampling coordinates to exclude.

## Details

Gower similarity is one minus the mean dissimilarity across informative
layers. Numeric differences are scaled by ranges in the local raster
window (including the reference); categorical values contribute zero for
a match or one otherwise. For continuous layers, Mahalanobis distance is
computed from a locally standardised covariance with a small ridge term;
similarity is one divided by one plus that distance. Without a mask,
candidates are not screened for physical accessibility. A mask reflects
only the information supplied. Field access still needs confirmation.

## Value

A list with per-site results, selected replacements with original IDs,
distances and scores, diagnostics for unassigned sites, the success
rate, and an indicator of whether a mask was applied.
