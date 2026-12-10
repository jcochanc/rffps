\name{balance_diagnostics}
\alias{balance_diagnostics}
\title{Compute Standardized Mean Differences}
\description{Compute Standardized Mean Differences.}
\usage{
balance_diagnostics(X, treatment, weights = NULL)
}
\arguments{
  \item{X}{Covariate matrix}
  \item{treatment}{Binary treatment vector}
  \item{weights}{Optional weight vector (for IPW balance check)}
}
\value{Data frame of SMDs per covariate}
