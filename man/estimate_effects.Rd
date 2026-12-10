\name{estimate_effects}
\alias{estimate_effects}
\title{Estimate Treatment Effects Using RFF Propensity Score Model}
\description{Estimate Treatment Effects Using RFF Propensity Score Model.}
\usage{
estimate_effects(model,
                             outcome,
                             methods = c("ipw", "matching", "dr"),
                             caliper = 0.1,
                             outcome_model = "linear", matching_replace = TRUE,
                             outcome_predictors = c("ps", "covariates"))
}
\arguments{
  \item{model}{An rffps_model object}
  \item{outcome}{Numeric outcome vector}
  \item{methods}{Character vector of methods to use}
  \item{caliper}{Caliper for matching (NULL = no caliper)}
  \item{outcome_model}{Outcome model type for DR estimator}
  \item{matching_replace}{Logical; allow control reuse in matching.}
  \item{outcome_predictors}{Use propensity scores ("ps") or original covariates ("covariates").}
}
\value{An rffps_estimates object}
\details{Confidence intervals, where returned, are approximate and have not been validated. Matching targets the ATT or matched-treated ATT; reused controls yield unavailable standard errors. AIPW is not cross-fitted.}
