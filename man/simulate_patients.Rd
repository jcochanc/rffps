\name{simulate_patients}
\alias{simulate_patients}
\title{Simulate Observational Medical Data with Nonlinear Confounding}
\description{Generates synthetic patient data where treatment assignment depends on covariates through nonlinear relationships, mimicking biological mechanisms.}
\usage{
simulate_patients(n = 1000, true_ate = 2.0,
                              nonlinearity = 1.0, seed = 42)
}
\arguments{
  \item{n}{Number of patients}
  \item{true_ate}{True average treatment effect}
  \item{nonlinearity}{Strength of nonlinear confounding (0 = linear, 1 = strong)}
  \item{seed}{Random seed}
}
\value{A list with X (covariates), treatment, outcome, true_ps, true_ate}
