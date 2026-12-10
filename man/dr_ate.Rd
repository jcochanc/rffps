\name{dr_ate}
\alias{dr_ate}
\title{Estimate Treatment Effect via Augmented Inverse Probability Weighting}
\description{Outcome regressions are fitted separately by treatment group using propensity scores (default) or original covariates. The supplied propensity scores and outcome models form the usual AIPW estimating equation.}
\usage{
dr_ate(outcome, treatment, ps, X = NULL, outcome_model = "linear", outcome_predictors = c("ps", "covariates"))
}
\arguments{
  \item{outcome}{Numeric outcome vector}
  \item{treatment}{Binary treatment vector}
  \item{ps}{Propensity score vector}
  \item{X}{Numeric covariate matrix used to estimate the propensity scores}
  \item{outcome_model}{Character: "linear" or "logistic"}
  \item{outcome_predictors}{Use propensity scores ("ps") or original covariates ("covariates").}
}
\value{List with ATE estimate and influence-function standard error}
\details{Confidence intervals, where returned, are approximate and have not been validated. Matching targets the ATT or matched-treated ATT; reused controls yield unavailable standard errors. AIPW is not cross-fitted.}
