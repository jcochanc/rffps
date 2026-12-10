\name{rosenbaum_bounds}
\alias{rosenbaum_bounds}
\title{Rosenbaum Sensitivity Analysis for Matched Pairs}
\description{Approximate one-sided signed-rank sensitivity bounds for disjoint matched pairs under a bounded treatment odds ratio model.}
\usage{
rosenbaum_bounds(outcome, treatment, ps,
                             gamma_seq = seq(1, 3, by = 0.25),
                             caliper = 0.1)
}
\arguments{
  \item{outcome}{Numeric outcome vector}
  \item{treatment}{Binary treatment vector}
  \item{ps}{Propensity score vector}
  \item{gamma_seq}{Sequence of Gamma values (odds ratio of hidden bias) to test}
  \item{by}{Input to the function.}
  \item{caliper}{Caliper for matching}
}
\value{Data frame of p-value bounds across Gamma values}
