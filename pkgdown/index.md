# OptiLHS

<div class="opti-hero">

<img src="optilhs-logo.png" alt="OptiLHS package logo" class="opti-logo" width="156">

<p class="opti-kicker">SOIL SURVEY DESIGN · R PACKAGE</p>

<h2>Make the key sampling decisions before fieldwork</h2>

<p>Compare sample sizes, find environmentally similar alternatives when a planned site is inaccessible, and explore a Random Forest design for a known raster target.</p>

<a class="btn btn-primary" href="articles/field-planning.html">Try the quick start</a>
<a class="btn btn-outline-primary" href="reference/index.html">Explore the functions</a>

</div>

## What you can do

| Decision | What OptiLHS gives you |
|:--|:--|
| **How many sites should I sample?** | Compare how well different sample sizes represent the environmental covariates, using repeated cLHS draws and marginal KL divergence. |
| **What if a site is inaccessible?** | Find nearby, environmentally similar cells. Apply an accessibility mask when you have one, and confirm access in the field. |
| **Can Random Forest help compare designs?** | Test a known raster response and compare the original and revised designs on the same held-out cells. |

## Install and launch in R

```r
# install.packages("remotes")
remotes::install_github("ccarbajal16/OptiLHS", dependencies = TRUE)
OptiLHS::launch_optilhs_app()
```

The same methods are available as R functions. The [worked example](articles/field-planning.html) walks through a synthetic grid from sample-size comparison to replacement and evaluation.

> A sample-size recommendation is conditional on your data and criterion. An accessible-looking candidate is not field clearance, and a raster-target experiment is not validation of a measured soil property.

[MIT license](LICENSE.html) · [Source code and issues](https://github.com/ccarbajal16/OptiLHS)
