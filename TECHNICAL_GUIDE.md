# OptiLHS technical guide

The [README](https://github.com/ccarbajal16/OptiLHS#optilhs) shows the same workflow available in Shiny and R.
OptiLHS uses `clhs` to generate designs. The package contributes tools for
comparing sample sizes and for evaluating replacements, and an additional
Random Forest comparison for a known continuous raster target.

## Comparing sizes

Supply a table of complete numeric environmental covariates. A size is
evaluated across repeated cLHS draws and reported with the number of usable
replicates. The comparison uses common population histogram breaks; the
recommendation reports the first tested size meeting the specified criterion.
Inspect the summary and plot, compare practical budgets, and report the
candidate sizes, seeds, number of bins, and rule used. Relative KL reduction
is relative to the tested range, not a predicted coverage probability.

## Siting replacements

Use raster layers with unique names and a projected CRS with metre units.
Give the original sites numeric `x` and `y`, and preferably a unique
`site_id`. The radius is measured between site coordinates and cell centres.
If available, supply a separate mask aligned to the covariate grid: 1 means
allowed by that mask, other values and NA are excluded. Supply already
occupied coordinates to avoid assigning cells twice. The original cells
and cells already assigned earlier in the input will not be proposed again.

Gower dissimilarity averages range-scaled numeric differences and categorical
mismatch indicators (constant numeric layers do not contribute). Numeric
scales come from the local window; scores for different original sites are
not necessarily directly comparable. For continuous layers, the Mahalanobis
option standardises the locally varying covariates and uses a small ridge
term for collinearity. The score is `1/(1+distance)`, so the same numeric
threshold has different meaning across metrics. The best-scoring, nearest,
or a random qualifying candidate can be selected. If nothing qualifies, the
original is retained in diagnostics without a replacement. Nothing here
models travel routes or verifies landowner permissions.

## Random Forest component

The target is one known continuous raster layer. Predictors are the other
varying layers. Candidate designs start with cLHS and update one selected
cell at a time. The objective is mean squared prediction error at common
tuning cells. Final scores use different, shared evaluation cells excluded
from the pool and the search. MSE changes may be negative on evaluation;
positive changes are not proof of better soil property predictions. A
separate experiment with georeferenced field observations and spatial
holdouts is needed for that claim.
