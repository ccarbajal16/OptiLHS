# Plan a soil survey before fieldwork

This worked example uses a small **synthetic** grid with 100 cells. The
aim is to show the decisions, not to recommend a real-world sample size
or verify access on the ground.

## 1. Prepare covariates

Use aligned rasters. To search for replacements within a radius in
metres, choose a projected coordinate reference system with metre units.

\
`knitr``::`[`opts_chunk`](https://rdrr.io/pkg/knitr/man/opts_chunk.html)`$``set``(``message ``=`` ``FALSE``, warning ``=`` ``FALSE``, fig.width ``=`` ``7``, fig.height ``=`` ``4.7``)`

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`OptiLHS`](https://github.com/ccarbajal16/OptiLHS)`)`\
\
`grid`` ``<-`` ``terra``::`[`rast`](https://rspatial.github.io/terra/reference/rast.html)`(``nrows ``=`` ``10``, ncols ``=`` ``10``, xmin ``=`` ``450000``, xmax ``=`` ``450500``,`\
`                    ymin ``=`` ``8700000``, ymax ``=`` ``8700500``, crs ``=`` ``"EPSG:32718"``)`\
`xy`` ``<-`` ``terra``::`[`xyFromCell`](https://rspatial.github.io/terra/reference/xyCellFrom.html)`(``grid``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``terra``::`[`ncell`](https://rspatial.github.io/terra/reference/dimensions.html)`(``grid``)``)``)`\
`elev`` ``<-`` ``terra``::`[`setValues`](https://rspatial.github.io/terra/reference/setValues.html)`(``grid``, ``2500`` ``+`` ``(``xy``[``, ``2``]`` ``-`` ``8700000``)`` ``/`` ``8``)`\
`green`` ``<-`` ``terra``::`[`setValues`](https://rspatial.github.io/terra/reference/setValues.html)`(``grid``, `[`sin`](https://rdrr.io/r/base/Trig.html)`(``xy``[``, ``1``]`` ``/`` ``120``)`` ``+`` `[`cos`](https://rdrr.io/r/base/Trig.html)`(``xy``[``, ``2``]`` ``/`` ``180``)``)`\
`wetness`` ``<-`` ``terra``::`[`setValues`](https://rspatial.github.io/terra/reference/setValues.html)`(``grid``, ``0.05`` ``*`` ``terra``::`[`values`](https://rspatial.github.io/terra/reference/values.html)`(``elev``)``[``, ``1``]`` ``+`\
`                           ``terra``::`[`values`](https://rspatial.github.io/terra/reference/values.html)`(``green``)``[``, ``1``]``)`\
`r`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``elev``, ``green``, ``wetness``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``r``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"elevation"``, ``"greenness"``, ``"wetness"``)`

## 2. Compare candidate sample sizes

Repeated cLHS draws estimate how much the sample’s marginal covariate
distributions differ from those of the whole grid. Lower KL divergence
means closer marginal distributions. The selected size depends on the
tested sizes, covariates and criterion; it is not a power calculation.

\
`sizes`` ``<-`` `[`optimize_sample_size`](../reference/optimize_sample_size.md)`(`[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``r``)``,`\
`  min_samples ``=`` ``10``, max_samples ``=`` ``40``, step_size ``=`` ``10``,`\
`  n_replicates ``=`` ``3``, n_bins ``=`` ``8``, seed ``=`` ``13``)`\
`sizes``$``summary_results`

    ##   sample_size    mean_kl       sd_kl n_success relative_improvement
    ## 1          10 0.11045137 0.030752469         3            0.0000000
    ## 2          20 0.03471135 0.010032022         3            0.7813210
    ## 3          30 0.01895964 0.006906378         3            0.9438128
    ## 4          40 0.01351295 0.004520591         3            1.0000000

\
`sizes``$``optimal_sample_size``   ``# NA if the criterion does not support a recommendation`

    ## [1] 40

\
`sizes``$``plot_kl`

![](field-planning_files/figure-html/size-1.png)

## 3. Replace an inaccessible planned site

Here the accessibility mask is illustrative: only cells with value 1 are
eligible. Candidate scores compare the original and replacement
covariate values. A distance threshold is straight-line distance, not
travel distance; check routes and permission before visiting.

\
`sites`` ``<-`` `[`simple_clhs_sampling`](../reference/simple_clhs_sampling.md)`(``r``, n_samples ``=`` ``20``, seed ``=`` ``13``)`\
`missing`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``site_id ``=`` ``"S01"``, ``sites``[``1``, `[`c`](https://rdrr.io/r/base/c.html)`(``"x"``, ``"y"``)``]``)`\
`access`` ``<-`` ``terra``::`[`setValues`](https://rspatial.github.io/terra/reference/setValues.html)`(``grid``, `[`as.integer`](https://rdrr.io/r/base/integer.html)`(``xy``[``, ``1``]`` ``>=`` ``450150``)``)`\
`replacement`` ``<-`` `[`process_inaccessible_sites`](../reference/process_inaccessible_sites.md)`(``missing``, ``r``,`\
`  buffer_distance ``=`` ``150``, similarity_threshold ``=`` ``0.75``,`\
`  accessibility_mask ``=`` ``access``, occupied_sites ``=`` ``sites``[``-``1``, ``]``)`\
`replacement``$``diagnostics`

    ##   site_id      x       y          status
    ## 1     S01 450125 8700025 candidate_found

\
`replacement``$``alternative_sites`

    ##    site_id      x       y distance_m similarity cell elevation  greenness
    ## 22     S01 450175 8700025         50  0.8897147   94  2503.125 -0.6112221
    ##    wetness
    ## 22 124.545

\
`mask_grid`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``access``, xy ``=`` ``TRUE``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``mask_grid``)``[``3``]`` ``<-`` ``"eligible"`\
`points`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``missing``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"x"``, ``"y"``)``]``, site ``=`` ``"Original (inaccessible)"``)``,`\
`                `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``replacement``$``alternative_sites``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"x"``, ``"y"``)``]``,`\
`                           site ``=`` ``"Candidate replacement"``)``)`\
`ggplot2``::`[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``mask_grid``, ``ggplot2``::`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``x``, ``y``)``)`` ``+`\
`  ``ggplot2``::`[`geom_tile`](https://ggplot2.tidyverse.org/reference/geom_tile.html)`(``ggplot2``::`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``fill ``=`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``eligible``)``)``, colour ``=`` ``"white"``)`` ``+`\
`  ``ggplot2``::`[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``data ``=`` ``points``, ``ggplot2``::`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``colour ``=`` ``site``, shape ``=`` ``site``)``,`\
`                      size ``=`` ``3.6``)`` ``+`\
`  ``ggplot2``::`[`scale_fill_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"0"`` ``=`` ``"#efeee7"``, ``"1"`` ``=`` ``"#bed5bd"``)``,`\
`                             labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Excluded"``, ``"Eligible"``)``, name ``=`` ``"Mask"``)`` ``+`\
`  ``ggplot2``::`[`scale_colour_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Original (inaccessible)"`` ``=`` ``"#943c32"``,`\
`                                          ``"Candidate replacement"`` ``=`` ``"#254f39"``)``)`` ``+`\
`  ``ggplot2``::`[`coord_equal`](https://ggplot2.tidyverse.org/reference/coord_fixed.html)`(``)`` ``+`\
`  ``ggplot2``::`[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"Easting (m)"``, y ``=`` ``"Northing (m)"``, colour ``=`` ``NULL``, shape ``=`` ``NULL``)`` ``+`\
`  ``ggplot2``::`[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`` ``+`\
`  ``ggplot2``::`[`theme`](https://ggplot2.tidyverse.org/reference/theme.html)`(``legend.position ``=`` ``"bottom"``)`

![Synthetic grid with mask-eligible cells, the original inaccessible
site, and its nearby
replacement](field-planning_files/figure-html/replacement-map-1.png)

A site without a qualifying replacement remains in
`replacement$diagnostics`. An existing site’s cell and any cell assigned
earlier are excluded from the next replacement search.

## 4. Compare designs with Random Forest

Choose a known, continuous raster layer as the response. The model only
uses the other layers as predictors. Tuning and evaluation cells are
disjoint, and the same evaluation cells are used for both designs.
Evaluation error can increase; lower error here does not validate
predictions of a field-measured soil variable.

\
`rf`` ``<-`` `[`rf_optimize_sampling`](../reference/rf_optimize_sampling.md)`(``r``, n_samples ``=`` ``20``, n_iterations ``=`` ``5``,`\
`  seed ``=`` ``13``, target_variable ``=`` ``"wetness"``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``initial ``=`` ``rf``$``initial_mse``, revised ``=`` ``rf``$``final_mse``)`

    ##    initial    revised 
    ## 0.09951308 0.06406079

If you just want an initial design and replacements, you can leave this
step out.

## Next steps

- [Function reference](../reference/index.md)
- [Malone et al. (2019): sample size and inaccessible sites in
  cLHS](https://doi.org/10.7717/peerj.6451)
