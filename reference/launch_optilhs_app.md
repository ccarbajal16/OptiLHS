# Launch OptiLHS Optimization Shiny App

Launches the cLHS (conditioned Latin Hypercube Sampling) Optimization
Shiny application. This app implements a three-module workflow for
optimizing soil sampling designs:

- Module 1: Sample size optimization using KL divergence analysis

- Module 2: Random Forest-based sampling optimization

- Module 3: Alternative site selection for inaccessible locations

## Usage

``` r
launch_optilhs_app(..., port = NULL, host = "127.0.0.1", launch.browser = TRUE)
```

## Arguments

- ...:

  Additional arguments passed to
  [`runApp`](https://rdrr.io/pkg/shiny/man/runApp.html)

- port:

  The port number for the Shiny app (default: NULL for automatic)

- host:

  The host IP address (default: "127.0.0.1")

- launch.browser:

  Whether to launch the app in browser (default: TRUE)

## Value

No return value, launches the Shiny application

## Details

The application requires environmental raster files (.tif format) as
input and provides comprehensive tools for:

- Determining optimal sample sizes using KL divergence methodology
  (Malone et al. 2019)

- Refining sampling locations using Random Forest optimization
  techniques

- Finding alternative sites when original locations are inaccessible

- Interactive visualization and export of results

## References

Malone BP, Minansy B, Brungard C. (2019). Some methods to improve the
utility of conditioned Latin hypercube sampling. PeerJ, 3, e6451.
[doi:10.7717/peerj.6451](https://doi.org/10.7717/peerj.6451)

Wadoux, Alexandre M.J-C.; Brus, Dick J.; Heuvelink, Gerard B.M. (2019).
Sampling design optimization for soil mapping with random forest.
Geoderma, 355, 113913.
[doi:10.1016/j.geoderma.2019.113913](https://doi.org/10.1016/j.geoderma.2019.113913)

## Examples

``` r
if (FALSE) { # \dontrun{
# Launch the app with default settings
launch_optilhs_app()

# Launch on specific port
launch_clhs_app(port = 3838)

# Launch without opening browser
launch_clhs_app(launch.browser = FALSE)
} # }
```
