#' atropos: The Atropos Distribution for Positive Data
#'
#' The Atropos distribution is a three-parameter family on the positive
#' half-line: a Gamma distribution whose rate is random, following a
#' truncated power law, with the Gamma shape tied to the power. Its density
#' is decreasing and its hazard decreases to a constant, so it suits positive
#' data with most of the mass near zero and a risk that falls with time.
#'
#' The package follows the conventions of the distributions in \pkg{stats}:
#' [datropos()], [patropos()], [qatropos()] and [ratropos()], plus the hazard
#' [hatropos()]. Moments are given by [atropos_moment()] and
#' [atropos_mean()], and the Laplace transform by [atropos_laplace()].
#'
#' [atropos_fit()] fits the distribution by maximum likelihood, with right
#' censoring, and compares it with its boundary models, the Gamma and the
#' Frullani exponential distributions. [atropos_reg()] fits a regression for
#' the mean, with the usual methods ([summary()], [predict()],
#' [residuals()], [simulate()]).
#'
#' @keywords internal
#' @importFrom stats coef vcov logLik nobs
"_PACKAGE"
