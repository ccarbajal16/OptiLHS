# OptiLHS

![OptiLHS package logo](optilhs-logo.png)

SOIL SURVEY DESIGN · R PACKAGE · VERSION 0.1.2

## Make the key sampling decisions before fieldwork

Compare sample sizes, find environmentally similar alternatives when a
planned site is inaccessible, and explore a Random Forest design for a
known raster target.

[Try the quick start](articles/field-planning.md) [Explore the
functions](reference/index.md)

## What you can do

| Decision | What OptiLHS gives you |
|:---|:---|
| **How many sites should I sample?** | Compare how well different sample sizes represent the environmental covariates, using repeated cLHS draws and marginal KL divergence. |
| **What if a site is inaccessible?** | Find nearby, environmentally similar cells. Apply an accessibility mask when you have one, and confirm access in the field. |
| **Can Random Forest help compare designs?** | Test a known raster response and compare the original and revised designs on the same held-out cells. |

## Install and launch in R

\
`# install.packages("remotes")`\
`remotes``::``install_github``(``"ccarbajal16/OptiLHS"``, dependencies ``=`` ``TRUE``)`\
`OptiLHS``::`[`launch_optilhs_app`](reference/launch_optilhs_app.md)`(``)`

The same methods are available as R functions. The [worked
example](articles/field-planning.md) walks through a synthetic grid from
sample-size comparison to replacement and evaluation.

> A sample-size recommendation is conditional on your data and
> criterion. An accessible-looking candidate is not field clearance, and
> a raster-target experiment is not validation of a measured soil
> property.


issues](https://github.com/ccarbajal16/OptiLHS)

## Maintainer and version

- **Maintainer:** Carlos Carbajal ([ccarbajal@educagis.com](mailto:ccarbajal@educagis.com))
- **Documented version:** 0.1.2 · [Changelog](news/index.html)
- **License:** [MIT](LICENSE.html) · [Source code and issues](https://github.com/ccarbajal16/OptiLHS)

## How to cite OptiLHS

Carbajal, C. (2026). *OptiLHS: Sample Size and Replacement Site Planning for Soil Surveys* (R package version 0.1.2). https://github.com/ccarbajal16/OptiLHS

```bibtex
@Manual{OptiLHS,
  title  = {OptiLHS: Sample Size and Replacement Site Planning for Soil Surveys},
  author = {Carlos Carbajal},
  year   = {2026},
  note   = {R package version 0.1.2},
  url    = {https://github.com/ccarbajal16/OptiLHS}
}
```

For the sampling methods, see the references in the [worked example](articles/field-planning.html).
