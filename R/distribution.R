#' The Atropos distribution
#'
#' Density, distribution function, quantile function, hazard function and
#' random generation for the Atropos distribution with power `alpha`, lower
#' rate `phi` and rate width `omega`.
#'
#' @details
#' The Atropos distribution has density
#' \deqn{f(x) = \frac{\alpha}{\Gamma(1 - \alpha)\, D}\,
#'   \frac{e^{-\phi x} - e^{-(\phi + \omega) x}}{x^{1 + \alpha}}, \qquad x > 0,}
#' with \eqn{D = (\phi + \omega)^\alpha - \phi^\alpha}, for
#' \eqn{0 < \alpha < 1}, \eqn{\phi \ge 0} and \eqn{\omega > 0}.
#'
#' It is a Gamma distribution with a random rate. If \eqn{T} has density
#' \eqn{\alpha t^{\alpha - 1} / D} on \eqn{(\phi, \phi + \omega)}, that is,
#' \eqn{T^\alpha} is uniform on \eqn{(\phi^\alpha, (\phi + \omega)^\alpha)},
#' and \eqn{X \mid T = t} is Gamma with shape \eqn{1 - \alpha} and rate
#' \eqn{t}, then \eqn{X} has the Atropos distribution. Equivalently
#' \eqn{X = G / T} with \eqn{G} a standard Gamma variable of shape
#' \eqn{1 - \alpha} independent of \eqn{T}. `ratropos()` uses this
#' representation, so it is exact and needs no numerical inversion.
#' In the terminology of Baker (2014, Section 2.2), the Atropos distribution is
#' a slash-type mixture of a Gamma parent whose shape, \eqn{1 - \alpha}, is
#' tied to the power \eqn{\alpha} of the mixing law; the tie is what makes the
#' density elementary.
#'
#' For \eqn{0 < \alpha < 1} and \eqn{\phi, \omega > 0} the distribution is
#' the jump law of the exact transition of a tempered stable
#' Ornstein-Uhlenbeck process, called DTS by Zhang (2011); Sabino and
#' Cufaro Petroni (2022, Remark 1) give the mixture above and the sampler that
#' `ratropos()` uses. Its `alpha = 0` boundary is the jump law of the
#' Gamma-Ornstein-Uhlenbeck process (Sabino and Cufaro Petroni, 2020).
#'
#' Near zero, \eqn{P(X \le x) \sim \alpha \omega x^{1 - \alpha} /
#' \{\Gamma(2 - \alpha) D\}}, so when `alpha` is close to 1 a visible part
#' of the mass lies below the smallest positive double (about 0.08% when
#' `alpha = 0.99`, `phi = 1`, `omega = 3`). As with [stats::rgamma()] for a
#' small shape, `ratropos()` then returns some exact zeros, which have zero
#' density; quantiles below the double range are returned as 0.
#'
#' The parameter `phi` is a rate (if \eqn{X} is Atropos with parameters
#' \eqn{(\alpha, \phi, \omega)}, then \eqn{cX} is Atropos with parameters
#' \eqn{(\alpha, \phi / c, \omega / c)}), and the shape is set by `alpha` and
#' the relative width \eqn{\psi = \omega / \phi}. The density is decreasing,
#' unbounded at zero when \eqn{\alpha > 0}, and its hazard decreases to
#' `phi`. If `phi > 0` the tail is exponential and all moments exist; if
#' `phi = 0` the tail is a power law, \eqn{P(X > x) \sim x^{-\alpha} /
#' \{\Gamma(1 - \alpha)\, \omega^\alpha\}}, and only moments of order less
#' than `alpha` are finite.
#'
#' Two limits are part of the family and accepted as parameter values when
#' `phi > 0`:
#' * `omega = 0`: the Gamma distribution with shape `1 - alpha` and rate
#'   `phi` (the limit as the rate width vanishes);
#' * `alpha = 0`: the Frullani exponential distribution of Baker (2014),
#'   an exponential distribution whose rate is log-uniform on
#'   \eqn{(\phi, \phi + \omega)}, with density
#'   \eqn{(e^{-\phi x} - e^{-(\phi + \omega) x}) / \{x \log(1 + \omega / \phi)\}}.
#'
#' The survival function is computed from its closed form,
#' \deqn{P(X > x) = \frac{1}{D}\left\{\frac{x^{-\alpha}(e^{-\phi x} -
#'   e^{-(\phi + \omega) x})}{\Gamma(1 - \alpha)} -
#'   \phi^\alpha Q(1 - \alpha, \phi x) +
#'   (\phi + \omega)^\alpha Q(1 - \alpha, (\phi + \omega) x)\right\},}
#' where \eqn{Q} is the regularised upper incomplete Gamma function. When this
#' expression loses accuracy by cancellation (small `alpha` or small
#' `omega / phi`), and always when `alpha = 0`, it is replaced by numerical
#' integration of the density. Quantiles are found by root finding inside
#' the bounds \eqn{G / (\phi + \omega) \le X \le G / \phi}.
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations. If `length(n) > 1`, the length is taken
#'   to be the number required.
#' @param alpha power, in \[0, 1).
#' @param phi lower rate, non-negative.
#' @param omega rate width, non-negative.
#' @param log,log.p logical; if `TRUE`, densities, hazards and probabilities
#'   are given on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are
#'   \eqn{P(X \le x)}, otherwise \eqn{P(X > x)}.
#'
#' @return `datropos()` gives the density, `patropos()` the distribution
#'   function, `qatropos()` the quantile function, `hatropos()` the hazard
#'   function and `ratropos()` random deviates. The numerical arguments other
#'   than `n` are recycled to the length of the longest. Invalid parameter
#'   values give `NaN`, with a warning.
#'
#' @references
#' Baker, R. (2014). Properties and applications of some distributions
#' derived from Frullani's integral. arXiv:1408.3490.
#' \doi{10.48550/arXiv.1408.3490}
#'
#' Sabino, P. and Cufaro Petroni, N. (2020). Gamma-related Ornstein-Uhlenbeck
#' processes and their simulation. *Journal of Statistical Computation and
#' Simulation*. \doi{10.1080/00949655.2020.1842408}
#'
#' Sabino, P. and Cufaro Petroni, N. (2022). Fast simulation of tempered
#' stable Ornstein-Uhlenbeck processes. *Computational Statistics*, 37,
#' 2517--2551. \doi{10.1007/s00180-022-01205-8}
#'
#' Zhang, S. (2011). Exact simulation of tempered stable Ornstein-Uhlenbeck
#' processes. *Journal of Statistical Computation and Simulation*, 81(11),
#' 1533--1544. \doi{10.1080/00949655.2010.494247}
#'
#' @seealso [atropos_moment()] for moments, [atropos_laplace()] for the
#'   Laplace transform and moment-generating function.
#'
#' @examples
#' x <- ratropos(1000, alpha = 0.4, phi = 1, omega = 3)
#' hist(x, breaks = 50, freq = FALSE)
#' curve(datropos(x, alpha = 0.4, phi = 1, omega = 3), add = TRUE, n = 500)
#'
#' patropos(1, alpha = 0.4, phi = 1, omega = 3)
#' qatropos(c(0.25, 0.5, 0.75), alpha = 0.4, phi = 1, omega = 3)
#'
#' # the hazard decreases to phi
#' hatropos(c(0.1, 1, 10, 100), alpha = 0.4, phi = 1, omega = 3)
#'
#' # limits: Gamma (omega = 0) and Frullani exponential (alpha = 0)
#' datropos(2, alpha = 0.4, phi = 1, omega = 0)
#' dgamma(2, shape = 0.6, rate = 1)
#' datropos(2, alpha = 0, phi = 1, omega = 3)
#' (exp(-2) - exp(-8)) / (2 * log(4))
#' @name Atropos
NULL

#' @rdname Atropos
#' @export
datropos <- function(x, alpha, phi, omega, log = FALSE) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]; alpha <- r[[2L]]; phi <- r[[3L]]; omega <- r[[4L]]
  st <- par_status(alpha, phi, omega)
  out <- rep(NA_real_, length(x))
  out[st$bad] <- NaN
  ok <- st$ok & !is.na(x)

  gam <- ok & omega == 0
  out[gam] <- stats::dgamma(x[gam], 1 - alpha[gam], rate = phi[gam],
                            log = TRUE)

  at <- ok & omega > 0
  out[at & (x < 0 | is.infinite(x))] <- -Inf
  zero <- at & x == 0
  # f(0) is infinite for alpha > 0 and omega / log(1 + omega / phi) at alpha = 0
  out[zero] <- ifelse(alpha[zero] > 0, Inf,
                      log(omega[zero]) + log_const(0, phi[zero], omega[zero]))
  pos <- at & x > 0 & is.finite(x)
  if (any(pos)) {
    a <- alpha[pos]; ph <- phi[pos]; om <- omega[pos]; xx <- x[pos]
    out[pos] <- log_const(a, ph, om) - (1 + a) * log(xx) - ph * xx +
      log1mexp(om * xx)
  }
  nan_warning(st$bad)
  if (log) out else exp(out)
}

#' @rdname Atropos
#' @export
patropos <- function(q, alpha, phi, omega, lower.tail = TRUE, log.p = FALSE) {
  r <- recycle(q, alpha, phi, omega)
  q <- r[[1L]]; alpha <- r[[2L]]; phi <- r[[3L]]; omega <- r[[4L]]
  st <- par_status(alpha, phi, omega)
  log_s <- rep(NA_real_, length(q))
  ok <- st$ok & !is.na(q)
  log_s[ok & q <= 0] <- 0
  log_s[ok & is.infinite(q) & q > 0] <- -Inf
  pos <- which(ok & q > 0 & is.finite(q))
  if (length(pos)) {
    log_s[pos] <- log_surv(q[pos], alpha[pos], phi[pos], omega[pos])
  }
  out <- finish_p(log_s, lower.tail, log.p)
  if (lower.tail && length(pos)) {
    # a small lower-tail probability is computed directly, not as 1 - S
    small <- pos[log_s[pos] > log(0.5)]
    if (length(small)) {
      lc <- log_cdf(q[small], alpha[small], phi[small], omega[small])
      out[small] <- if (log.p) lc else exp(lc)
    }
  }
  out[st$bad] <- NaN
  nan_warning(st$bad)
  out
}

#' @rdname Atropos
#' @export
qatropos <- function(p, alpha, phi, omega, lower.tail = TRUE, log.p = FALSE) {
  r <- recycle(p, alpha, phi, omega)
  p <- r[[1L]]; alpha <- r[[2L]]; phi <- r[[3L]]; omega <- r[[4L]]
  st <- par_status(alpha, phi, omega)
  out <- rep(NA_real_, length(p))
  out[st$bad] <- NaN

  lp <- if (log.p) p else suppressWarnings(log(p))
  bad_p <- !is.na(p) & (is.nan(lp) | lp > 0)
  lp[bad_p] <- NA
  # targets on both scales: log P(X <= x) and log P(X > x)
  lother <- log1mexp(-lp)
  lother[!is.na(lp) & lp == 0] <- -Inf
  if (lower.tail) {
    lcdf <- lp
    lsurv <- lother
  } else {
    lcdf <- lother
    lsurv <- lp
  }

  ok <- st$ok & !is.na(lsurv)
  out[ok & lsurv == 0] <- 0
  out[ok & lsurv == -Inf] <- Inf
  todo <- which(ok & lsurv < 0 & lsurv > -Inf)
  for (i in todo) {
    out[i] <- q_one(lcdf[i], lsurv[i], alpha[i], phi[i], omega[i])
  }
  out[bad_p & !st$bad] <- NaN
  nan_warning(st$bad | bad_p)
  out
}

#' @rdname Atropos
#' @export
ratropos <- function(n, alpha, phi, omega) {
  if (length(n) > 1L) n <- length(n)
  if (length(n) != 1L || is.na(n) || n < 0 || !is.finite(n)) {
    stop("invalid arguments", call. = FALSE)
  }
  n <- floor(n)
  if (n == 0) return(numeric(0))
  alpha <- rep_len(alpha, n)
  phi <- rep_len(phi, n)
  omega <- rep_len(omega, n)
  st <- par_status(alpha, phi, omega)
  out <- rep(NA_real_, n)
  out[st$bad] <- NaN
  ok <- which(st$ok)
  if (length(ok)) {
    a <- alpha[ok]; ph <- phi[ok]; om <- omega[ok]
    u <- stats::runif(length(ok))
    # latent rate T with T^alpha uniform on (phi^alpha, (phi + omega)^alpha),
    # written so that it is stable as alpha -> 0 (log-uniform rate) and
    # omega -> 0 (fixed rate)
    log_t <- numeric(length(ok))
    zero <- ph == 0
    frul <- !zero & a == 0
    int <- !zero & !frul
    log_t[zero] <- log(om[zero]) + log(u[zero]) / a[zero]
    log_t[frul] <- log(ph[frul]) + u[frul] * log1p(om[frul] / ph[frul])
    log_t[int] <- log(ph[int]) +
      log1p(u[int] * expm1(a[int] * log1p(om[int] / ph[int]))) / a[int]
    out[ok] <- stats::rgamma(length(ok), shape = 1 - a) / exp(log_t)
  }
  nan_warning(st$bad)
  out
}

#' @rdname Atropos
#' @export
hatropos <- function(x, alpha, phi, omega, log = FALSE) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]; alpha <- r[[2L]]; phi <- r[[3L]]; omega <- r[[4L]]
  st <- par_status(alpha, phi, omega)
  out <- suppressWarnings(
    datropos(x, alpha, phi, omega, log = TRUE) -
      patropos(x, alpha, phi, omega, lower.tail = FALSE, log.p = TRUE)
  )
  # the hazard decreases to phi
  inf <- st$ok & !is.na(x) & is.infinite(x) & x > 0
  out[inf] <- log(phi[inf])
  out[st$ok & !is.na(x) & x < 0] <- -Inf
  out[st$bad] <- NaN
  nan_warning(st$bad)
  if (log) out else exp(out)
}

# ---------------------------------------------------------------------------
# Internals
# ---------------------------------------------------------------------------

#' log P(X > x) for x > 0 finite and valid parameters (vectorised)
#'
#' Closed form where it is accurate; otherwise log(1 - F) when F < 1/2 (F
#' from its own closed form or the mixture integral), and numerical
#' integration of the density in the upper tail.
#' @noRd
log_surv <- function(x, alpha, phi, omega) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]
  alpha <- r[[2L]]
  phi <- r[[3L]]
  omega <- r[[4L]]
  out <- rep(NA_real_, length(x))
  gam <- omega == 0
  out[gam] <- stats::pgamma(x[gam], 1 - alpha[gam], rate = phi[gam],
                            lower.tail = FALSE, log.p = TRUE)
  cf <- which(!gam & alpha > 0)
  if (length(cf)) {
    out[cf] <- log_surv_closed(x[cf], alpha[cf], phi[cf], omega[cf])
  }
  fr <- which(!gam & alpha == 0)
  if (length(fr)) {
    out[fr] <- log_surv_frullani(x[fr], phi[fr], omega[fr])
  }
  fail <- which(!gam & is.na(out) & phi > 0)
  if (length(fail)) {
    out[fail] <- log_tail_gl(x[fail], alpha[fail], phi[fail], omega[fail],
                             upper = TRUE)
  }
  fail <- which(!gam & is.na(out))
  if (length(fail)) {
    lc <- log_cdf(x[fail], alpha[fail], phi[fail], omega[fail])
    low <- lc < log(0.5)
    out[fail[low]] <- log1mexp(-lc[low])
    for (i in fail[!low]) {
      out[i] <- log_surv_integral(x[i], alpha[i], phi[i], omega[i])
    }
  }
  out
}

#' log P(X <= x) for x > 0 finite and valid parameters (vectorised)
#' @noRd
log_cdf <- function(x, alpha, phi, omega) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]
  alpha <- r[[2L]]
  phi <- r[[3L]]
  omega <- r[[4L]]
  out <- rep(NA_real_, length(x))
  gam <- omega == 0
  out[gam] <- stats::pgamma(x[gam], 1 - alpha[gam], rate = phi[gam],
                            log.p = TRUE)
  cf <- which(!gam & alpha > 0)
  if (length(cf)) {
    out[cf] <- log_cdf_closed(x[cf], alpha[cf], phi[cf], omega[cf])
  }
  fr <- which(!gam & alpha == 0)
  if (length(fr)) {
    out[fr] <- log_cdf_frullani(x[fr], phi[fr], omega[fr])
  }
  fail <- which(!gam & is.na(out) & phi > 0)
  if (length(fail)) {
    out[fail] <- log_tail_gl(x[fail], alpha[fail], phi[fail], omega[fail],
                             upper = FALSE)
  }
  zero <- which(!gam & is.na(out) & phi == 0)
  if (length(zero)) {
    out[zero] <- log_cdf_phi0(x[zero], alpha[zero], omega[zero])
  }
  for (i in which(!gam & is.na(out))) {
    out[i] <- log_cdf_mixture(x[i], alpha[i], phi[i], omega[i])
  }
  out
}

#' log P(X <= x) for phi = 0 (alpha > 0), without cancellation
#'
#' Integrating the density f(y) = alpha y^(-1-alpha) (1 - exp(-omega y)) /
#' (Gamma(1 - alpha) omega^alpha) from 0 to x and putting t = omega y gives
#' P(X <= x) = alpha J(omega x) / Gamma(1 - alpha), with
#' J(z) = int_0^z t^(-1-alpha) (1 - exp(-t)) dt, a positive integral. The
#' closed form subtracts terms of order 1 whose difference is of order
#' alpha, so it fails for small alpha; this form keeps the factor alpha
#' outside. For z <= 1, J is the alternating series
#' sum_{n >= 1} (-1)^(n+1) z^(n - alpha) / (n! (n - alpha)); for z > 1,
#' J(z) = J(1) + int_0^log(z) exp(-alpha s) (1 - exp(-exp(s))) ds.
#' @noRd
log_cdf_phi0 <- function(x, alpha, omega) {
  lz <- log(omega) + log(x)
  alpha <- rep_len(alpha, length(lz))
  out <- vapply(seq_along(lz), function(i) {
    a <- alpha[i]
    log(a) - lgamma(1 - a) + log_j_phi0(lz[i], a)
  }, numeric(1))
  pmin(out, 0)
}

#' log J(z) for log_cdf_phi0(), from lz = log(z) (z may overflow)
#' @noRd
log_j_phi0 <- function(lz, alpha) {
  series <- function(z) {
    n <- 1:30
    sum((-1)^(n + 1) * z^(n - 1) / (factorial(n) * (n - alpha)))
  }
  if (lz <= 0) {
    return((1 - alpha) * lz + log(series(exp(lz))))
  }
  g <- function(s) exp(-alpha * s) * (-expm1(-exp(s)))
  rest <- stats::integrate(g, 0, lz, rel.tol = 1e-12, abs.tol = 0,
                           subdivisions = 2000L)$value
  log(series(1) + rest)
}

#' Frullani exponential (alpha = 0, phi > 0, omega > 0): closed forms
#'
#' Baker (2014, Section 3) gives P(X > x) = {E1(phi x) - E1(b x)} / log(b / phi),
#' b = phi + omega. Since E1(z) = -gamma - log z + Ein(z),
#' P(X <= x) = {Ein(b x) - Ein(phi x)} / log(b / phi). For b x <= 2 the
#' distribution function is summed term by term; otherwise the survival
#' function is taken from E1, and NA is returned where the difference of the
#' two E1 values loses more than about four digits (omega x small), so that
#' the caller integrates instead.
#' @noRd
log_cdf_frullani <- function(x, phi, omega) {
  r <- recycle(x, phi, omega)
  x <- r[[1L]]
  phi <- r[[2L]]
  omega <- r[[3L]]
  out <- rep(NA_real_, length(x))
  lL <- log(log1p(omega / phi))
  small <- (phi + omega) * x <= 2
  out[small] <- log(ein_diff(x[small], phi[small], omega[small])) - lL[small]
  big <- which(!small)
  if (length(big)) {
    ls <- log_surv_frullani(x[big], phi[big], omega[big])
    out[big] <- log1mexp(-ls)
  }
  out
}

log_surv_frullani <- function(x, phi, omega) {
  r <- recycle(x, phi, omega)
  x <- r[[1L]]
  phi <- r[[2L]]
  omega <- r[[3L]]
  out <- rep(NA_real_, length(x))
  lL <- log(log1p(omega / phi))
  small <- (phi + omega) * x <= 2
  if (any(small)) {
    lf <- log(ein_diff(x[small], phi[small], omega[small])) - lL[small]
    out[small] <- log1mexp(-lf)
  }
  big <- which(!small)
  if (length(big)) {
    e1p <- log_e1(phi[big] * x[big])
    e1b <- log_e1((phi[big] + omega[big]) * x[big])
    d <- e1p - e1b
    ok <- d > 1e-3
    v <- e1p + log1mexp(pmax(d, 1e-300)) - lL[big]
    v[!ok] <- NA_real_
    out[big] <- v
  }
  out
}

#' Either tail by Gauss-Legendre quadrature of the mixture representation
#'
#' With v = log T, T^alpha is uniform on (phi^alpha, b^alpha), so v has
#' density alpha exp(alpha v) / D on (log phi, log b) (1 / log(b / phi) when
#' alpha = 0), and P(X > x) = E Q(1 - alpha, exp(v) x), P(X <= x) =
#' E P(1 - alpha, exp(v) x). Two rules (48 and 96 nodes) are compared on the
#' log scale; NA is returned where they differ by more than 1e-10, so that the
#' caller falls back to adaptive integration. Needs phi > 0.
#' @noRd
log_tail_gl <- function(x, alpha, phi, omega, upper) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]; alpha <- r[[2L]]; phi <- r[[3L]]; omega <- r[[4L]]
  lo <- log(phi)
  width <- log1p(omega / phi)
  k <- 1 - alpha
  lw <- ifelse(alpha > 0, log(alpha) - log_mass(pmax(alpha, 1e-300), phi, omega),
               -log(log1p(omega / phi)))
  lf <- function(v) {
    q <- stats::pgamma(exp(v) * x, k, lower.tail = !upper, log.p = TRUE)
    q + alpha * v + lw
  }
  a <- log_gl(lf, lo, width, 48L)
  b <- log_gl(lf, lo, width, 96L)
  # a log probability cannot exceed 0; rounding near 1 may push it above
  ifelse(is.finite(a) & is.finite(b) & abs(a - b) < 1e-10, pmin(b, 0),
         NA_real_)
}

#' log D, with D = omega^alpha when phi = 0
#' @noRd
log_d_any <- function(alpha, phi, omega) {
  ifelse(phi > 0, log_mass(alpha, pmax(phi, 1e-300), omega),
         alpha * log(omega))
}

#' Closed form of log P(X > x) (alpha > 0), scaled by exp(phi x) to avoid
#' underflow; NA where cancellation could cost more than about 1e-10
#' (relative)
#'
#' D P(X > x) = A - B + C, with A = x^-alpha (e^-phi x - e^-b x) / Gamma(k),
#' B = phi^alpha Q(k, phi x), C = b^alpha Q(k, b x), k = 1 - alpha,
#' b = phi + omega.
#' @noRd
log_surv_closed <- function(x, alpha, phi, omega) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]
  alpha <- r[[2L]]
  phi <- r[[3L]]
  omega <- r[[4L]]
  k <- 1 - alpha
  b <- phi + omega
  a_term <- exp(-alpha * log(x) - lgamma(k)) * (-expm1(-omega * x))
  b_term <- ifelse(phi > 0,
                   exp(alpha * log(phi) +
                         stats::pgamma(phi * x, k, lower.tail = FALSE,
                                       log.p = TRUE) + phi * x),
                   0)
  c_term <- exp(alpha * log(b) +
                  stats::pgamma(b * x, k, lower.tail = FALSE, log.p = TRUE) +
                  phi * x)
  num <- a_term - b_term + c_term
  out <- suppressWarnings(-phi * x + log(num) - log_d_any(alpha, phi, omega))
  rel <- 8 * .Machine$double.eps * (a_term + b_term + c_term) / num
  out[!is.finite(out) | !(num > 0) | !(rel < 1e-10) | out > 0] <- NA
  out
}

#' Closed form of log P(X <= x) (alpha > 0); NA where inaccurate
#'
#' D P(X <= x) = b^alpha P(k, b x) - phi^alpha P(k, phi x) - A, with P the
#' regularised lower incomplete Gamma function. Near zero the three terms
#' are of order x^k and their difference is alpha omega x^k / Gamma(k + 1),
#' so there is no catastrophic cancellation unless alpha is small.
#' @noRd
log_cdf_closed <- function(x, alpha, phi, omega) {
  r <- recycle(x, alpha, phi, omega)
  x <- r[[1L]]
  alpha <- r[[2L]]
  phi <- r[[3L]]
  omega <- r[[4L]]
  k <- 1 - alpha
  b <- phi + omega
  l1 <- alpha * log(b) + stats::pgamma(b * x, k, log.p = TRUE)
  l2 <- ifelse(phi > 0,
               alpha * log(pmax(phi, 1e-300)) +
                 stats::pgamma(phi * x, k, log.p = TRUE),
               -Inf)
  l3 <- -alpha * log(x) - lgamma(k) - phi * x + log1mexp(omega * x)
  t2 <- exp(l2 - l1)
  t3 <- exp(l3 - l1)
  num <- 1 - t2 - t3
  out <- suppressWarnings(l1 + log(num) - log_d_any(alpha, phi, omega))
  rel <- 8 * .Machine$double.eps * (1 + t2 + t3) / num
  out[!is.finite(out) | !(num > 0) | !(rel < 1e-10) | out > 0] <- NA
  out
}

#' Latent rate T as a function of u in (0, 1), for one parameter triple:
#' T^alpha is uniform on (phi^alpha, (phi + omega)^alpha), written to be
#' stable as alpha -> 0 (log-uniform) and omega -> 0
#' @noRd
latent_rate <- function(u, alpha, phi, omega) {
  if (phi == 0) return(omega * u^(1 / alpha))
  l <- log1p(omega / phi)
  if (alpha == 0) return(phi * exp(u * l))
  phi * exp(log1p(u * expm1(alpha * l)) / alpha)
}

#' log P(X <= x) as the mixture average of the Gamma distribution function,
#' P(X <= x) = int_0^1 P(1 - alpha, T(u) x) du
#' @noRd
log_cdf_mixture <- function(x, alpha, phi, omega) {
  k <- 1 - alpha
  g <- function(u) stats::pgamma(latent_rate(u, alpha, phi, omega) * x, k)
  v <- stats::integrate(g, 0, 1, rel.tol = 1e-12, abs.tol = 0,
                        subdivisions = 2000L, stop.on.error = FALSE)
  # nocov start: integrate() has not failed on any tested input
  if (v$message != "OK") {
    warning("numerical integration of the distribution function: ",
            v$message, call. = FALSE)
  }
  # nocov end
  log(v$value)
}

#' log P(X > x) by numerical integration of the density (upper tail)
#'
#' P(X > x) = c exp(-phi x) x^(-alpha) I, with
#' I = int_0^Inf (1 + u)^(-1 - alpha) exp(-phi x u) (1 - exp(-omega x (1 + u))) du.
#' Used only where phi > 0 (for phi = 0 the closed form has no cancellation).
#' @noRd
log_surv_integral <- function(x, alpha, phi, omega) {
  px <- phi * x
  ox <- omega * x
  g <- function(u) {
    (1 + u)^(-1 - alpha) * exp(-px * u) * (-expm1(-ox * (1 + u)))
  }
  # The integrand varies on the scale 1 near u = 0 and decays on the scale
  # 1 / (phi x): integrate (0, 1) directly, (1, U) on the log scale and
  # (U, Inf) in the variable v = phi x u, with U = max(2, 1 / (phi x)).
  big <- max(2, 1 / px)
  pieces <- list(
    list(f = g, lo = 0, hi = 1),
    list(f = function(t) g(exp(t)) * exp(t), lo = 0, hi = log(big)),
    list(f = function(v) g(v / px) / px, lo = px * big, hi = Inf)
  )
  total <- 0
  for (pc in pieces) {
    v <- stats::integrate(pc$f, pc$lo, pc$hi, rel.tol = 1e-12, abs.tol = 0,
                          subdivisions = 2000L, stop.on.error = FALSE)
    # nocov start: integrate() has not failed on any tested input
    if (v$message != "OK") {
      warning("numerical integration of the survival function: ",
              v$message, call. = FALSE)
    }
    # nocov end
    total <- total + v$value
  }
  log_const(alpha, phi, omega) - px - alpha * log(x) + log(total)
}

#' One quantile. lp is log P(X <= x) and lq is log P(X > x) at the target;
#' the equation is solved on the smaller of the two tails, in log x.
#' @noRd
q_one <- function(lp, lq, alpha, phi, omega) {
  k <- 1 - alpha
  if (omega == 0) {
    return(stats::qgamma(lq, k, rate = phi, lower.tail = FALSE, log.p = TRUE))
  }
  lower <- lp < log(0.5)
  # f is decreasing in y = log x in both cases
  f <- if (lower) {
    function(y) lp - log_cdf(exp(y), alpha, phi, omega)
  } else {
    function(y) log_surv(exp(y), alpha, phi, omega) - lq
  }
  # G / (phi + omega) <= X <= G / phi, G ~ Gamma(1 - alpha, 1)
  lo <- stats::qgamma(lq, k, rate = phi + omega, lower.tail = FALSE,
                      log.p = TRUE)
  hi <- if (phi > 0) {
    stats::qgamma(lq, k, rate = phi, lower.tail = FALSE, log.p = TRUE)
  } else {
    NA_real_
  }
  if (lower) {
    lo <- stats::qgamma(lp, k, rate = phi + omega, log.p = TRUE)
    if (phi > 0) hi <- stats::qgamma(lp, k, rate = phi, log.p = TRUE)
  }
  # quantiles beyond the double range are returned as 0 or Inf
  y_max <- log(.Machine$double.xmax)
  y_min <- log(.Machine$double.xmin)
  y_hi <- if (is.finite(hi) && hi > 0) log(hi) else NA_real_
  if (is.na(y_hi)) {
    # phi = 0: power-law tail; search upwards from the lower bound
    y_hi <- if (lo > 0) log(lo) + 1 else 0
  }
  # also guards against rounding at the analytic bounds
  while (f(y_hi) > 0) {
    y_hi <- y_hi + 2
    if (y_hi > y_max) return(Inf)
  }
  y_lo <- if (lo > 0) log(lo) else y_hi - 1
  while (f(y_lo) < 0) {
    y_lo <- y_lo - 2
    if (y_lo < y_min) return(0)
  }
  if (y_hi - y_lo < 1e-14) return(exp(y_lo)) # nocov
  exp(stats::uniroot(f, c(y_lo, y_hi), tol = 1e-13)$root)
}
