library(shiny)
library(shinydashboard)
library(shinyWidgets)
library(plotly)
library(leaflet)
library(dplyr)

# Use exactly the same implementations as the installed R package.
optimize_sample_size <- OptiLHS::optimize_sample_size
rf_optimize_sampling <- OptiLHS::rf_optimize_sampling
process_inaccessible_sites <- OptiLHS::process_inaccessible_sites

source("interface.R", local = TRUE, encoding = "UTF-8")
source("logic.R", local = TRUE, encoding = "UTF-8")
shinyApp(ui = ui, server = server)
