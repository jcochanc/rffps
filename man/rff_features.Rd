\name{rff_features}
\alias{rff_features}
\title{Generate Random Fourier Feature Map}
\description{Approximates an RBF kernel via Bochner's theorem using random frequency sampling.}
\usage{
rff_features(X, D, sigma = NULL, seed = NULL, standardize = TRUE)
}
\arguments{
  \item{X}{Numeric matrix of covariates (n x p)}
  \item{D}{Number of random Fourier features}
  \item{sigma}{Bandwidth parameter for the RBF kernel in standardized covariate space. If NULL, uses the median heuristic.}
  \item{seed}{Random seed for reproducibility}
  \item{standardize}{Logical; center and scale using training data.}
}
\value{A list with the transformed feature matrix Z (n x D) and the RFF parameters}
