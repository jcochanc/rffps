\name{matching_ate}
\alias{matching_ate}
\title{Backward-compatible alias for matching_att(). This estimates ATT, not ATE.}
\description{Backward-compatible alias for matching_att(). This estimates ATT, not ATE..}
\usage{
matching_ate(outcome, treatment, ps, caliper = NULL, replace = TRUE)
}
\arguments{
  \item{outcome}{Numeric outcome vector.}
  \item{treatment}{Binary treatment vector (0/1).}
  \item{ps}{Propensity scores strictly between zero and one.}
  \item{caliper}{Maximum propensity score distance; NULL disables the caliper.}
  \item{replace}{Logical; allow control reuse.}
}
\value{List with ATT estimate and approximate standard error}
\details{Confidence intervals, where returned, are approximate and have not been validated. Matching targets the ATT or matched-treated ATT; reused controls yield unavailable standard errors. AIPW is not cross-fitted.}
