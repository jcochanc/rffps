\name{predict.rffps_model}
\alias{predict.rffps_model}
\title{Predict propensity scores from a fitted RFFPS model}
\description{Predict propensity scores from a fitted RFFPS model.}
\usage{
\method{predict}{rffps_model}(object, newdata = NULL, ...)
}
\arguments{
  \item{object}{Fitted rffps_model object.}
  \item{newdata}{Numeric covariate matrix with training column order; NULL returns fitted scores.}
  \item{...}{Additional arguments (currently unused).}
}
\value{Predicted probabilities.}
