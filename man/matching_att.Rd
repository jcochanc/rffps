\name{matching_att}
\alias{matching_att}
\title{Estimate ATT via Greedy 1:1 Nearest-Neighbor Matching on Propensity Score}
\description{Matching supports replacement; without replacement the treated-unit processing order can affect the greedy matches. The reported standard error is a simple paired-difference approximation and does not account for propensity-score estimation.}
\usage{
matching_att(outcome, treatment, ps, caliper = NULL, replace = TRUE)
}
\arguments{
  \item{outcome}{Numeric outcome vector}
  \item{treatment}{Binary treatment vector}
  \item{ps}{Propensity score vector}
  \item{caliper}{Maximum allowable PS distance. If NULL, no caliper.}
  \item{replace}{Logical; allow control reuse.}
}
\value{List with ATT estimate and approximate standard error}
\details{Confidence intervals, where returned, are approximate and have not been validated. Matching targets the ATT or matched-treated ATT; reused controls yield unavailable standard errors. AIPW is not cross-fitted.}
