\name{rff_propensity}
\alias{rff_propensity}
\title{Estimate Propensity Scores via Random Fourier Features}
\description{Estimate Propensity Scores via Random Fourier Features.}
\usage{
rff_propensity(X, treatment,
                           D = NULL, D_grid = c(50, 100, 200, 500),
                           sigma = NULL, cv_folds = 5, seed = 42,
                           lambda = 1e-4, standardize = TRUE)
}
\arguments{
  \item{X}{Numeric matrix of covariates}
  \item{treatment}{Binary treatment vector (0/1)}
  \item{D}{Number of RFF features. If NULL, selected by cross-validation.}
  \item{D_grid}{Grid of D values for CV (used if D is NULL)}
  \item{sigma}{RBF bandwidth. If NULL, median heuristic is used.}
  \item{cv_folds}{Number of CV folds}
  \item{seed}{Random seed}
  \item{lambda}{Positive ridge penalty on the summed logistic loss; intercept excluded.}
  \item{standardize}{Logical; center and scale using training data.}
}
\value{An rffps_model object}
\details{Dense feature matrices are materialized during fitting. Cross-validation selects feature dimension, not bandwidth or penalty jointly. Scores are clipped to [1e-6, 1-1e-6].}
\examples{
d <- simulate_patients(n = 100)
m <- rff_propensity(d$X, d$treatment, D = 10)
predict(m, d$X[1:3, , drop = FALSE])
}
