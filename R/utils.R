# Internal helpers shared by the distribution functions.
#
# Parameter space (the "closed" Atropos family):
#   0 <= alpha < 1, phi >= 0, omega >= 0, with
#   alpha = 0 (Frullani exponential) and omega = 0 (Gamma) allowed only
#   when phi > 0. Inside the family the density is
#     f(x) = c * x^(-1 - alpha) * exp(-phi x) * (1 - exp(-omega x)),
#   c = alpha / (Gamma(1 - alpha) * D), D = (phi + omega)^alpha - phi^alpha.

#' Recycle arguments to a common length, as the d/p/q/r functions of stats do
#' @noRd
recycle <- function(...) {
  args <- list(...)
  n <- max(lengths(args))
  if (any(lengths(args) == 0L)) n <- 0L
  lapply(args, function(a) if (n == 0L) a[0L] else rep_len(a, n))
}

#' Which parameter triples are valid (NA where any parameter is NA)
#' @noRd
valid_par <- function(alpha, phi, omega) {
  ok <- is.finite(alpha) & is.finite(phi) & is.finite(omega) &
    alpha >= 0 & alpha < 1 & phi >= 0 & omega >= 0
  ok & !(phi == 0 & (alpha == 0 | omega == 0))
}

#' Bookkeeping common to all vectorised functions: NA inputs give NA,
#' invalid parameters give NaN with a warning
#' @noRd
par_status <- function(alpha, phi, omega) {
  na <- is.na(alpha) | is.na(phi) | is.na(omega)
  bad <- !na & !valid_par(alpha, phi, omega)
  list(na = na, bad = bad, ok = !na & !bad)
}

nan_warning <- function(bad) {
  if (any(bad)) warning("NaNs produced", call. = FALSE)
}

#' log(1 - exp(-a)) for a > 0 (Maechler's log1mexp)
#' @noRd
log1mexp <- function(a) {
  out <- a
  small <- which(a <= log(2))
  big <- which(a > log(2))
  out[small] <- log(-expm1(-a[small]))
  out[big] <- log1p(-exp(-a[big]))
  out
}

#' log(exp(z) - 1) for z > 0
#' @noRd
log_expm1 <- function(z) {
  out <- z
  big <- which(z > 30)
  small <- which(z <= 30)
  out[big] <- z[big] + log1p(-exp(-z[big]))
  out[small] <- log(expm1(z[small]))
  out
}

#' log of the normalising constant c of the density, for valid parameters
#' with omega > 0 (vectorised)
#'
#' alpha > 0, phi > 0: log(alpha) - lgamma(1 - alpha) - log D, with
#'   log D = alpha log(phi) + log(expm1(alpha log1p(omega / phi)))
#' alpha > 0, phi = 0: D = omega^alpha
#' alpha = 0: c = 1 / log1p(omega / phi) (the limit of the above)
#' @noRd
log_const <- function(alpha, phi, omega) {
  out <- numeric(length(alpha))
  frul <- alpha == 0
  zero <- !frul & phi == 0
  int <- !frul & !zero
  out[frul] <- -log(log1p(omega[frul] / phi[frul]))
  out[zero] <- log(alpha[zero]) - lgamma(1 - alpha[zero]) -
    alpha[zero] * log(omega[zero])
  out[int] <- log(alpha[int]) - lgamma(1 - alpha[int]) -
    log_mass(alpha[int], phi[int], omega[int])
  out
}

#' log D = log((phi + omega)^alpha - phi^alpha) for alpha > 0, phi > 0
#' @noRd
log_mass <- function(alpha, phi, omega) {
  alpha * log(phi) + log_expm1(alpha * log1p(omega / phi))
}

#' Standard rounding of a probability on the requested scale
#' @noRd
finish_p <- function(log_s, lower.tail, log.p) {
  # log_s is the log survival probability
  out <- if (lower.tail) log1mexp(-log_s) else log_s
  out[log_s == 0 & lower.tail] <- -Inf
  if (log.p) out else exp(out)
}
