\name{kkt_sssvcqr}
\alias{kkt_sssvcqr}
\title{KKT diagnostics for an SS-SVCQR fit}
\description{
Computes nonsmooth first-order diagnostic quantities for fitted SS-SVCQR
coefficients. When the fit stores ADMM dual variables, the diagnostics use the
dual certificate associated with the check-loss residual split and the group
shrinkage split.
}
\usage{
kkt_sssvcqr(y, Z, X, fit, L_sym = NULL, D_vec = NULL,
  components_list = NULL, lambda1 = fit$lambda1, lambda2 = fit$lambda2,
  w = fit$weights, tau = fit$tau)
}
\arguments{
\item{y, Z, X}{Model inputs used for fitting.}
\item{fit}{A fitted \code{sssvcqr} object.}
\item{L_sym, D_vec, components_list}{Optional graph quantities. If omitted,
they are rebuilt from the fitted object's graph metadata.}
\item{lambda1, lambda2, w, tau}{Penalty, weight, and quantile settings.}
}
\value{
A list with global stationarity norms, deviation stationarity residuals after
removing the centering-constraint normal space, group subgradient violations,
inactive group margins, check-loss subgradient violations, residual
feasibility, degree-weighted centering violations, and the maximum diagnostic
violation.
}
