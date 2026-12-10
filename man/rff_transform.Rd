\name{rff_transform}
\alias{rff_transform}
\title{Apply Existing RFF Parameters to New Data}
\description{Apply Existing RFF Parameters to New Data.}
\usage{
rff_transform(X, rff_params)
}
\arguments{
  \item{X}{Numeric matrix of new covariates}
  \item{rff_params}{List returned by rff_features()}
}
\value{Feature matrix Z}
