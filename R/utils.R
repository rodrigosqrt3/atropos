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

#' log E1(z) for z > 0 (vectorised), E1(z) = int_z^Inf exp(-t) / t dt
#'
#' z <= 1: E1 = -gamma - log(z) + Ein(z), with the entire function
#'   Ein(z) = sum_{k >= 1} (-1)^(k + 1) z^k / (k k!);
#' z > 1: exp(z) E1(z) by its continued fraction
#'   1 / (z + 1 - 1^2 / (z + 3 - 2^2 / (z + 5 - ...))),
#' evaluated with the modified Lentz algorithm. Checked against numerical
#' integration in test-distribution.R.
#' @noRd
log_e1 <- function(z) {
  out <- numeric(length(z))
  small <- which(z <= 1)
  if (length(small)) {
    zs <- z[small]
    out[small] <- log(-0.57721566490153286 - log(zs) + ein_series(zs))
  }
  big <- which(z > 1)
  if (length(big)) {
    # modified Lentz evaluation of the continued fraction; values that have
    # converged leave the active set (at most ~90 terms for z > 1)
    zb <- z[big]
    b <- zb + 1
    c <- rep(1e300, length(zb))
    d <- 1 / b
    h <- d
    res <- numeric(length(zb))
    act <- seq_along(zb)
    for (i in 1:500) {
      an <- -i * i
      b <- b + 2
      d <- 1 / (an * d + b)
      c <- b + an / c
      del <- c * d
      h <- h * del
      done <- abs(del - 1) < 1e-16
      if (any(done)) {
        res[act[done]] <- h[done]
        act <- act[!done]
        if (!length(act)) break
        b <- b[!done]; c <- c[!done]; d <- d[!done]; h <- h[!done]
      }
    }
    res[act] <- h  # nocov (not reached: the fraction converges for z > 1)
    out[big] <- log(res) - zb
  }
  out
}

#' Ein(z) = sum_{k >= 1} (-1)^(k + 1) z^k / (k k!), for moderate z >= 0
#' @noRd
ein_series <- function(z) {
  s <- numeric(length(z))
  term <- z   # z^k / k!
  for (k in 1:80) {
    if (k > 1) term <- term * z / k
    s <- s + (if (k %% 2 == 1) 1 else -1) * term / k
    if (all(term / k < 1e-17 * abs(s))) break
  }
  s
}

#' Ein(b x) - Ein(phi x) with b = phi + omega, term by term (no cancellation),
#' for b x <= 2
#' @noRd
ein_diff <- function(x, phi, omega) {
  s <- numeric(length(x))
  bx <- (phi + omega) * x
  r <- ifelse(phi > 0, log1p(omega / pmax(phi, 1e-300)), Inf)
  for (k in 1:80) {
    # (b x)^k - (phi x)^k = (b x)^k (1 - (phi / b)^k), finite for b x <= 2
    dk <- bx^k * (-expm1(-k * r))
    t <- dk / (k * exp(lgamma(k + 1)))
    s <- s + (if (k %% 2 == 1) 1 else -1) * t
    if (all(abs(t) < 1e-17 * abs(s))) break
  }
  s
}

#' Gauss-Legendre nodes and weights on (-1, 1), by the Golub-Welsch method
#' (eigen-decomposition of the Jacobi matrix of the Legendre polynomials)
#' @noRd
gauss_legendre <- function(n) {
  k <- seq_len(n - 1L)
  b <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1L)] <- b
  J[cbind(k + 1L, k)] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = 2 * e$vectors[1L, o]^2)
}

gl_cache <- new.env(parent = emptyenv())

gl_nodes <- function(n) {
  key <- as.character(n)
  if (is.null(gl_cache[[key]])) gl_cache[[key]] <- gauss_legendre(n)
  gl_cache[[key]]
}

#' log of int_lo^(lo + width) exp(lf(v)) dv by an n-point Gauss-Legendre
#' rule, row-wise: lf is a function of a matrix of nodes (one row per
#' integral). The width is passed directly so that narrow intervals keep
#' their relative accuracy.
#' @noRd
log_gl <- function(lf, lo, width, n) {
  g <- gl_nodes(n)
  half <- width / 2
  v <- lo + outer(half, g$x + 1)
  l <- lf(v) + rep(log(g$w), each = length(lo))
  m <- apply(l, 1L, max)
  m[!is.finite(m)] <- 0
  log(rowSums(exp(l - m))) + m + log(half)
}
