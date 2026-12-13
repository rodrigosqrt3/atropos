#' Moments of the Atropos distribution
#'
#' Raw moments of any real order, and the mean, variance, skewness and
#' kurtosis of the Atropos distribution.
#'
#' @details
#' From the representation \eqn{X = G / T} (see [Atropos]),
#' \eqn{E(X^r) = E(G^r)\, E(T^{-r})}, with
#' \eqn{E(G^r) = \Gamma(1 - \alpha + r) / \Gamma(1 - \alpha)} and, for
#' \eqn{\phi > 0} and \eqn{b = \phi + \omega},
#' \deqn{E(T^{-r}) = \frac{\alpha}{D} \frac{b^{\alpha - r} - \phi^{\alpha - r}}{\alpha - r}
#'   \quad (r \ne \alpha), \qquad
#'   E(T^{-\alpha}) = \frac{\alpha}{D} \log(b / \phi).}
#' The moment of order `r` is finite for \eqn{r > -(1 - \alpha)} when
#' `phi > 0`, and for \eqn{-(1 - \alpha) < r < \alpha} when `phi = 0`;
#' otherwise it is `Inf`. At `alpha = 0` (Frullani exponential) the mixing
#' factor is \eqn{(\phi^{-r} - b^{-r}) / \{r \log(b / \phi)\}}, which is
#' equation 8 of Baker (2014); at `omega = 0` (Gamma) it is \eqn{\phi^{-r}}.
#'
#' The coefficient of variation, skewness and kurtosis do not depend on `phi`
#' (it is a rate parameter). `atropos_kurtosis()` gives the kurtosis
#' \eqn{E\{(X - \mu)^4\} / \sigma^4}, not the excess kurtosis.
#'
#' @param r order of the moment, a real number.
#' @inheritParams Atropos
#'
#' @return A numeric vector; the arguments are recycled. Invalid parameters
#'   give `NaN` with a warning.
#'
#' @references
#' Baker, R. (2014). Properties and applications of some distributions
#' derived from Frullani's integral. arXiv:1408.3490.
#' \doi{10.48550/arXiv.1408.3490}
#'
#' @examples
#' atropos_mean(alpha = 0.4, phi = 1, omega = 3)
#' mean(ratropos(1e5, alpha = 0.4, phi = 1, omega = 3))
#'
#' # fractional and negative moments
#' atropos_moment(c(-0.5, 0.5, 2), alpha = 0.4, phi = 1, omega = 3)
#'
#' # with phi = 0 the tail is a power law: no mean
#' atropos_moment(c(0.2, 0.5), alpha = 0.4, phi = 0, omega = 3)
#' @export
atropos_moment <- function(r, alpha, phi, omega) {
  a <- recycle(r, alpha, phi, omega)
  r <- a[[1L]]; alpha <- a[[2L]]; phi <- a[[3L]]; omega <- a[[4L]]
  st <- par_status(alpha, phi, omega)
  out <- rep(NA_real_, length(r))
  out[st$bad] <- NaN
  ok <- which(st$ok & !is.na(r))
  if (length(ok)) {
    out[ok] <- moment_raw(r[ok], alpha[ok], phi[ok], omega[ok])
  }
  nan_warning(st$bad)
  out
}

#' @rdname atropos_moment
#' @export
atropos_mean <- function(alpha, phi, omega) {
  atropos_moment(1, alpha, phi, omega)
}

#' @rdname atropos_moment
#' @export
atropos_var <- function(alpha, phi, omega) {
  central(alpha, phi, omega)$var
}

#' @rdname atropos_moment
#' @export
atropos_skewness <- function(alpha, phi, omega) {
  m <- central(alpha, phi, omega)
  m$m3 / m$var^1.5
}

#' @rdname atropos_moment
#' @export
atropos_kurtosis <- function(alpha, phi, omega) {
  m <- central(alpha, phi, omega)
  m$m4 / m$var^2
}

#' Laplace transform and moment-generating function of the Atropos
#' distribution
#'
#' @details
#' The Laplace transform is
#' \deqn{E(e^{-sX}) = \frac{(\phi + \omega + s)^\alpha - (\phi + s)^\alpha}
#'   {(\phi + \omega)^\alpha - \phi^\alpha},}
#' finite for \eqn{s > -\phi}. The moment-generating function is
#' \eqn{M(t) = E(e^{tX})}, the Laplace transform at \eqn{s = -t}; it is finite
#' for \eqn{t < \phi} and infinite otherwise, so it exists in a
#' neighbourhood of zero only when `phi > 0`. At `alpha = 0` the transform is
#' \eqn{\log\{(\phi + \omega + s) / (\phi + s)\} / \log(1 + \omega / \phi)}
#' (Baker, 2014, Section 2.1), and at `omega = 0` it is the Gamma transform
#' \eqn{\{\phi / (\phi + s)\}^{1 - \alpha}}.
#'
#' @param s argument of the Laplace transform.
#' @param t argument of the moment-generating function.
#' @inheritParams Atropos
#'
#' @return A numeric vector; the arguments are recycled. Values outside the
#'   domain of convergence are `Inf`.
#'
#' @references
#' Baker, R. (2014). Properties and applications of some distributions
#' derived from Frullani's integral. arXiv:1408.3490.
#' \doi{10.48550/arXiv.1408.3490}
#'
#' @examples
#' atropos_laplace(c(0, 1, 10), alpha = 0.4, phi = 1, omega = 3)
#' mean(exp(-ratropos(1e5, alpha = 0.4, phi = 1, omega = 3)))
#'
#' atropos_mgf(c(0.5, 0.99, 1), alpha = 0.4, phi = 1, omega = 3)
#' @export
atropos_laplace <- function(s, alpha, phi, omega) {
  a <- recycle(s, alpha, phi, omega)
  s <- a[[1L]]; alpha <- a[[2L]]; phi <- a[[3L]]; omega <- a[[4L]]
  st <- par_status(alpha, phi, omega)
  out <- rep(NA_real_, length(s))
  out[st$bad] <- NaN
  ok <- st$ok & !is.na(s)
  out[ok & s == 0] <- 1
  out[ok & s != 0 & phi + s <= 0] <- Inf
  i <- which(ok & s != 0 & phi + s > 0)
  if (length(i)) {
    a <- alpha[i]; ph <- phi[i]; om <- omega[i]; ss <- s[i]
    v <- numeric(length(i))
    gam <- om == 0
    frul <- !gam & a == 0
    int <- !gam & !frul
    v[gam] <- (1 - a[gam]) * (log(ph[gam]) - log(ph[gam] + ss[gam]))
    v[frul] <- log(log1p(om[frul] / (ph[frul] + ss[frul]))) -
      log(log1p(om[frul] / ph[frul]))
    if (any(int)) {
      log_d <- function(p) {
        ifelse(p > 0, log_mass(a[int], pmax(p, 1e-300), om[int]),
               a[int] * log(om[int]))
      }
      v[int] <- log_d(ph[int] + ss[int]) - log_d(ph[int])
    }
    out[i] <- exp(v)
  }
  nan_warning(st$bad)
  out
}

#' @rdname atropos_laplace
#' @export
atropos_mgf <- function(t, alpha, phi, omega) {
  atropos_laplace(-t, alpha, phi, omega)
}

# ---------------------------------------------------------------------------
# Internals
# ---------------------------------------------------------------------------

#' E(X^r) for valid parameters (vectorised)
#' @noRd
moment_raw <- function(r, alpha, phi, omega) {
  k <- 1 - alpha
  out <- rep(Inf, length(r))
  fin <- r > -k & (phi > 0 | r < alpha)
  out[fin & r == 0] <- 1
  i <- which(fin & r != 0)
  if (!length(i)) return(out)
  r <- r[i]; a <- alpha[i]; ph <- phi[i]; om <- omega[i]; k <- k[i]
  log_g <- lgamma(k + r) - lgamma(k)
  log_t <- numeric(length(i))           # log E(T^-r)
  gam <- om == 0
  zero <- !gam & ph == 0
  frul <- !gam & !zero & a == 0
  int <- !gam & !zero & !frul
  log_t[gam] <- -r[gam] * log(ph[gam])
  log_t[zero] <- log(a[zero]) - log(a[zero] - r[zero]) -
    r[zero] * log(om[zero])
  if (any(frul)) {
    l <- log1p(om[frul] / ph[frul])
    rr <- r[frul]
    # phi^-r (1 - (1 + psi)^-r) / (r L)
    log_t[frul] <- -rr * log(ph[frul]) + log(-expm1(-rr * l) / (rr * l))
  }
  if (any(int)) {
    l <- log1p(om[int] / ph[int])
    aa <- a[int]; rr <- r[int]
    d <- aa - rr
    ratio <- ifelse(abs(d) < 1e-10, l, expm1(d * l) / d)
    log_t[int] <- -rr * log(ph[int]) + log(aa) + log(ratio) -
      log(expm1(aa * l))
  }
  out[i] <- exp(log_g + log_t)
  out
}

#' Variance and third and fourth central moments
#' @noRd
central <- function(alpha, phi, omega) {
  a <- recycle(alpha, phi, omega)
  nan_warning(par_status(a[[1L]], a[[2L]], a[[3L]])$bad)
  m <- suppressWarnings(
    lapply(1:4, function(j) atropos_moment(j, a[[1L]], a[[2L]], a[[3L]]))
  )
  mu <- m[[1L]]
  list(
    var = ifelse(is.infinite(m[[2L]]), Inf, m[[2L]] - mu^2),
    m3 = m[[3L]] - 3 * mu * m[[2L]] + 2 * mu^3,
    m4 = m[[4L]] - 4 * mu * m[[3L]] + 6 * mu^2 * m[[2L]] - 3 * mu^4
  )
}
