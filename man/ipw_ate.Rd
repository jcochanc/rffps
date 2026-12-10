\name{ipw_ate}
\alias{ipw_ate}
\title{Estimate Average Treatment Effect via IPW}
\description{Estimate Average Treatment Effect via IPW.}
\usage{
ipw_ate(outcome, treatment, ps, stabilized = TRUE)
}
\arguments{
  \item{outcome}{Numeric outcome vector}
  \item{treatment}{Binary treatment vector}
  \item{ps}{Propensity score vector}
  \item{stabilized}{Use normalized (Hájek) weighted means; FALSE uses the Horvitz-Thompson form}
}
\value{List with ATE estimate and standard error}
\details{Confidence intervals, where returned, are approximate and have not been validated. Matching targets the ATT or matched-treated ATT; reused controls yield unavailable standard errors. AIPW is not cross-fitted.}
