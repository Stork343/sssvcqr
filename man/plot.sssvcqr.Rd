\name{plot.sssvcqr}
\alias{plot.sssvcqr}
\title{Plot an SS-SVCQR fit}
\description{
Displays spatial deviation surfaces, local coefficient surfaces, residual
surfaces, or ADMM convergence traces for a fitted SS-SVCQR model. Spatial maps
use inverse-distance interpolation on the first two coordinate columns, with
observed locations overlaid and a diverging numeric colorbar.
}
\usage{
\method{plot}{sssvcqr}(x, type = c("deviation", "coefficient", "residual",
  "convergence"), index = 1L, ...)
}
\arguments{
\item{x}{A fitted \code{sssvcqr} object.}
\item{type}{Plot type. \code{"deviation"} displays the estimated spatial
deviation \code{delta[, index]}; \code{"coefficient"} displays the local total
coefficient \code{beta_spatial[, index]}; \code{"residual"} displays response
minus fitted conditional quantile; and \code{"convergence"} displays ADMM
primal and dual residual traces.}
\item{index}{Index of the candidate local covariate for deviation and local
coefficient plots. It is ignored for residual and convergence plots.}
\item{...}{Additional graphical arguments passed to \code{\link[graphics]{plot}}.}
}
\value{The input object, invisibly.}
\details{
For spatial plot types, the horizontal and vertical axes are the first two
columns of \code{x$u}. These are the coordinates supplied to
\code{\link{ss_svcqr}} when the model was fitted, so they may be raw coordinates
or scaled coordinates depending on the user's input. The fitted quantity is
rendered as a gridded surface for readability, with observed locations overlaid
as small reference marks. Blue colors represent smaller values, white colors
are near the middle of the displayed range, and red colors represent larger
values. The colorbar reports the numeric scale for the plotted quantity. The
convergence plot keeps a line legend for the four ADMM residual traces instead
of a colorbar.
}
\examples{
dat <- simulate_sssvcqr_data(n = 20, q = 1, p = 2, seed = 2)
fit <- ss_svcqr(dat$y, dat$Z, dat$X, dat$u,
  lambda1 = 5, lambda2 = 0.1, k_nn = 4,
  control = list(max_iter = 10, warn_nonconvergence = FALSE))
plot(fit, type = "deviation", index = 1)
}
