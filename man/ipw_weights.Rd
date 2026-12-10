\name{ipw_weights}
\alias{ipw_weights}
\title{Compute IPW Weights from Propensity Scores}
\description{Compute IPW Weights from Propensity Scores.}
\usage{
ipw_weights(ps, treatment, stabilized = TRUE)
}
\arguments{
  \item{ps}{Propensity score vector}
  \item{treatment}{Binary treatment vector}
  \item{stabilized}{Use stabilized weights}
}
\value{Numeric weight vector}
