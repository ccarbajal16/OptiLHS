\name{calculate_kl_divergence}
\alias{calculate_kl_divergence}
\title{Calculate Marginal Histogram KL Divergence}
\usage{
calculate_kl_divergence(population_data, sample_data, n_bins = 25)
}
\arguments{
\item{population_data,sample_data}{Nonempty data frames with matching finite
numeric covariates. Sample values must fall within the population support for
each varying covariate.}
\item{n_bins}{Number of equal-width population bins (at least two).}
}
\description{
Compares the sample histogram to the population histogram separately for each
varying covariate. Empty sample bins contribute zero; a sample in an empty
population bin is rejected rather than silently smoothed.
}
\value{Mean marginal sample-to-population KL divergence in nats.}
\keyword{internal}
