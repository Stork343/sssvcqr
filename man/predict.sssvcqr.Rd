\name{predict.sssvcqr}
\alias{predict.sssvcqr}
\title{Predict from an SS-SVCQR fit}
\description{
Returns fitted quantiles or local coefficient surfaces from an SS-SVCQR model.
For new locations, spatial deviations are extrapolated from nearest training
locations. If \code{k > 1}, inverse-distance weights average the \code{k}
nearest fitted deviation vectors. The \code{method = "harmonic"} option instead
builds a joint training-query graph and solves a graph harmonic extension for
the query-node deviation fields. The \code{method = "spline"} option fits a
thin-plate spline surface to each nonzero estimated deviation field and predicts
the continuous coefficient surface at the query locations.
}
\usage{
\method{predict}{sssvcqr}(object, Znew = NULL, Xnew = NULL, unew = NULL,
  k = 1L, method = c("auto", "nearest", "idw", "harmonic", "spline"),
  spline_k = NULL, type = c("response", "coefficients"), ...)
}
\arguments{
\item{object}{A fitted \code{sssvcqr} object.}
\item{Znew}{New global covariate matrix. Required when the model has global
\code{Z} covariates and \code{Xnew} is supplied.}
\item{Xnew}{New local-candidate covariate matrix. If omitted, training fitted
values or coefficient surfaces are returned.}
\item{unew}{New coordinate matrix. Required for prediction at locations other
than the training observations.}
\item{k}{Number of nearest neighbors used to extrapolate spatial deviations.}
\item{method}{Deviation extrapolation method. \code{"auto"} preserves the
legacy behavior: nearest-neighbor extrapolation when \code{k = 1} and
inverse-distance averaging when \code{k > 1}.}
\item{spline_k}{Optional basis dimension for \code{method = "spline"}. If
\code{NULL}, a conservative basis dimension is chosen from the training size.}
\item{type}{Return fitted responses or local coefficient surfaces.}
\item{...}{Unused.}
}
\value{A numeric vector of predicted quantiles or a matrix of local coefficients.}
