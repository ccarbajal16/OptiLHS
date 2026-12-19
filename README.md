<div align="center">
  <img src="inst/shiny-app/www/hex-Opti-LHS.png" alt="OptiLHS hex logo" width="180">
</div>

# OptiLHS

[![Version 0.1.2](https://img.shields.io/badge/version-0.1.2-blue)](DESCRIPTION)
[![R](https://img.shields.io/badge/language-R-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Shiny 1.7.0 or newer](https://img.shields.io/badge/Shiny-%E2%89%A5%201.7.0-1380AE)](https://shiny.posit.co/)
[![MIT license](https://img.shields.io/badge/MIT%20license-yellow)](LICENSE.md)

**Plan how many sites to sample and what to do when a site is inaccessible.**

[Documentation](https://ccarbajal16.github.io/OptiLHS/) · [Quick start](https://ccarbajal16.github.io/OptiLHS/articles/field-planning.html) · [Function reference](https://ccarbajal16.github.io/OptiLHS/reference/index.html)

OptiLHS builds on the `clhs` R package. Its focus is on the decisions around
a conditioned Latin hypercube sample, not on reimplementing cLHS itself.

| Decision | What OptiLHS provides |
| --- | --- |
| How many sites should I sample? | Compares candidate sizes on how well their samples represent the covariates. |
| What if I cannot reach a planned site? | Shortlists nearby cells with similar covariates, optionally limited by a supplied accessibility mask. |
| Can a Random Forest help compare designs? | Compares the initial cLHS design and a revised design for one explicitly selected, known raster layer. |

## Install from GitHub

### Recommended: pak

In R, run:

```r
# Install pak once, if needed:
install.packages("pak")
pak::pkg_install("ccarbajal16/OptiLHS", dependencies = TRUE)
```

The `dependencies = TRUE` option also installs the optional packages
used by the Shiny interface. Once installed, open the app with:

```r
OptiLHS::launch_optilhs_app()
```

<details>
<summary>Alternative: remotes</summary>

```r
# Install remotes once, if needed:
install.packages("remotes")
remotes::install_github("ccarbajal16/OptiLHS", dependencies = TRUE)
```

</details>

## Reproducible example

```r
library(OptiLHS)

grid <- terra::rast(nrows = 10, ncols = 10, xmin = 450000, xmax = 450500,
                    ymin = 8700000, ymax = 8700500, crs = "EPSG:32718")
xy <- terra::xyFromCell(grid, seq_len(terra::ncell(grid)))
elev <- terra::setValues(grid, 2500 + (xy[, 2] - 8700000) / 8)
green <- terra::setValues(grid, sin(xy[, 1] / 120) + cos(xy[, 2] / 180))
wetness <- terra::setValues(grid, 0.05 * terra::values(elev)[, 1] +
                           terra::values(green)[, 1])
r <- c(elev, green, wetness)
names(r) <- c("elevation", "greenness", "wetness")

sizes <- optimize_sample_size(as.data.frame(r),
  min_samples = 10, max_samples = 40, step_size = 10,
  n_replicates = 3, n_bins = 8, seed = 13)
sizes$summary_results
sizes$optimal_sample_size   # NA if the criterion does not support a recommendation

sites <- simple_clhs_sampling(r, n_samples = 20, seed = 13)
missing <- data.frame(site_id = "S01", sites[1, c("x", "y")])
access <- terra::setValues(grid, as.integer(xy[, 1] >= 450150))
replacement <- process_inaccessible_sites(missing, r,
  buffer_distance = 150, similarity_threshold = 0.75,
  accessibility_mask = access, occupied_sites = sites[-1, ])
replacement$diagnostics
replacement$alternative_sites

rf <- rf_optimize_sampling(r, n_samples = 20, n_iterations = 5,
  seed = 13, target_variable = "wetness")
c(initial = rf$initial_mse, revised = rf$final_mse)
```

## Interpret the results

* **Sample size:** KL divergence measures how closely a sample represents the
  input distributions. The default relative criterion compares tested sizes;
  it is not a confidence level, power calculation, or universal optimum.
* **Replacement sites:** The radius is a straight-line distance in metres.
  Use the same projected metric CRS for all inputs. A mask value of 1 makes
  a cell eligible; a mask is not proof of physical access. Without a mask,
  the package reports environmental candidates only. Confirm access on the ground.
* **Random Forest:** Select the raster response explicitly. The shared
  evaluation cells are not used to choose swaps. A revised design can have
  higher evaluation error; lower error does not validate predictions of a
  measured soil property. Random raster holdout is not spatial validation.

## References

- [Minasny & McBratney (2006), conditioned Latin hypercube sampling](https://doi.org/10.1016/j.cageo.2005.12.009).
- [Malone et al. (2019), sample size and inaccessible sites in cLHS](https://doi.org/10.7717/peerj.6451).
- [Wadoux et al. (2019), Random Forest sampling design for soil mapping](https://doi.org/10.1016/j.geoderma.2019.113913). The OptiLHS raster-target experiment is not a replication of their soil mapping analysis.

