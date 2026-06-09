\name{cv_ss_svcqr}
\alias{cv_ss_svcqr}
\title{Spatially blocked cross-validation for SS-SVCQR}
\description{
Evaluates a grid of sparsity and smoothness penalties using spatially blocked
cross-validation and held-out check loss.
}
\usage{
cv_ss_svcqr(y, Z, X, u, tau = 0.5, lambda1_seq, lambda2_seq,
  k_nn = 10L, k_nn_seq = NULL, K_folds = 5L, folds = NULL, adaptive_weights = TRUE,
  lambda1_pilot = NULL, lambda2_pilot = NULL, a_stabilizer = 0.01,
  gamma_power = 1, w = NULL, control = list(max_iter = 500L,
  tol_pri = 1e-04, tol_dual = 0.001), fold_seed = 1L,
  verbose = FALSE, lambda1_scale = c("none", "sqrt_n"),
  selection_rule = c("min", "one_se", "smooth_min"),
  prediction_method = c("auto", "nearest", "idw", "harmonic", "spline"),
  prediction_method_seq = NULL, prediction_spline_k = NULL,
  graph_normalized = TRUE, graph_normalized_seq = NULL,
  graph_symmetrize = c("union", "mutual"),
  graph_symmetrize_seq = NULL, graph_sigma = NULL,
  graph_sigma_seq = NULL)
}
\arguments{
\item{y, Z, X, u, tau}{Model inputs passed to \code{\link{ss_svcqr}}.}
\item{lambda1_seq, lambda2_seq}{Penalty grids.}
\item{k_nn}{Number of nearest neighbors for graph construction when
\code{k_nn_seq} is not supplied.}
\item{k_nn_seq}{Optional nearest-neighbor graph-size grid.}
\item{K_folds}{Number of spatial folds when \code{folds} is not supplied.}
\item{folds}{Optional integer fold labels.}
\item{adaptive_weights}{Whether to estimate adaptive group weights by pilot
fits. When \code{TRUE} and \code{w} is not supplied, pilot weights are
estimated within each training fold to avoid validation leakage.}
\item{lambda1_pilot, lambda2_pilot}{Optional pilot penalties.}
\item{a_stabilizer, gamma_power}{Adaptive weight parameters.}
\item{w}{Optional precomputed group weights.}
\item{control}{ADMM control list.}
\item{fold_seed}{Random seed for fold construction.}
\item{verbose}{Print progress messages.}
\item{lambda1_scale}{Optional scaling rule for the sparsity grid. The
\code{"sqrt_n"} rule multiplies \code{lambda1_seq} by \code{sqrt(n / 120)}.}
\item{selection_rule}{Use the minimum-CV-loss candidate, a one-standard-error
rule that favors fewer selected fields and stronger sparsity, or
\code{"smooth_min"}, which keeps the minimum-CV estimator tuning parameters but
prefers harmonic/spline extrapolation when it is within one standard error of
the best prediction method for the same estimator.}
\item{prediction_method}{Deviation extrapolation method used inside validation
folds; see \code{\link{predict.sssvcqr}}.}
\item{prediction_method_seq}{Optional prediction-method grid. When supplied,
cross-validation selects both the estimator tuning parameters and the
out-of-sample deviation extrapolation method.}
\item{prediction_spline_k}{Optional spline basis dimension used when
\code{prediction_method = "spline"}.}
\item{graph_normalized, graph_symmetrize, graph_sigma}{Default graph
construction options.}
\item{graph_normalized_seq, graph_symmetrize_seq, graph_sigma_seq}{Optional
graph construction grids.}
}
\value{An object of class \code{sssvcqr_cv} with CV losses, graph settings, and
the selected penalty/graph configuration.}
