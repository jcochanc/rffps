\name{cv_rff}
\alias{cv_rff}
\title{Cross-Validate Number of Random Fourier Features}
\description{Selects optimal D via k-fold cross-validation on propensity score log-loss.}
\usage{
cv_rff(X, treatment,
                   D_grid = c(50, 100, 200, 500, 1000),
                   k = 5, sigma = NULL, seed = 42, lambda = 1e-4, standardize = TRUE)
}
\arguments{
  \item{X}{Numeric matrix of covariates}
  \item{treatment}{Binary treatment vector (0/1)}
  \item{D_grid}{Vector of candidate D values}
  \item{k}{Number of CV folds}
  \item{sigma}{Bandwidth in standardized covariate space. If NULL, uses the median heuristic.}
  \item{seed}{Random seed}
  \item{lambda}{Positive ridge penalty on the summed logistic loss; intercept excluded.}
  \item{standardize}{Logical; center and scale using training data.}
}
\value{List with best_D, cv_results data frame}
