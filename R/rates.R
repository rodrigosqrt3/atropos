#' The Atropos distribution as a mixture of exponential distributions
#'
#' Density of the rate \eqn{\Lambda} in the representation of the Atropos
#' distribution as an exponential distribution with a random rate: if
#' \eqn{X \mid \Lambda} is exponential with rate \eqn{\Lambda}, then \eqn{X}
#' is Atropos.
#'
#' @details
#' The Atropos density is completely monotone, since
#' \deqn{f(x) = c \int_\phi^{\phi + \omega} x^{-\alpha} e^{-t x}\, dt}
#' and \eqn{x^{-\alpha}} is itself a mixture of exponential functions. It is
#' therefore a mixture of exponential distributions, with rate
#' \eqn{\Lambda = T / B}, where \eqn{T} is the latent rate of [Atropos] and
#' \eqn{B} is an independent Beta variable with parameters
#' \eqn{(1 - \alpha, \alpha)}; this follows from writing the Gamma variable
#' of shape \eqn{1 - \alpha} as \eqn{E B} with \eqn{E} standard exponential.
#' The density of \eqn{\Lambda} is
#' \deqn{w(\lambda) = \frac{c}{\Gamma(1 + \alpha)\,\lambda}
#'   \{(\lambda - \phi)^\alpha - (\lambda - \phi - \omega)_+^\alpha\},
#'   \qquad \lambda > \phi,}
#' with \eqn{c = \alpha / \{\Gamma(1 - \alpha) D\}} the constant of the
#' Atropos density. Every rate exceeds `phi`, which is why the hazard
#' decreases to `phi`; for \eqn{\alpha > 0} the density decays like
#' \eqn{\lambda^{\alpha - 2}}, so the mean rate is infinite. At `alpha = 0`
#' \eqn{\Lambda} is log-uniform on \eqn{(\phi, \phi + \omega)}, the Frullani
#' exponential mixture of Baker (2014); at `omega = 0` it is \eqn{\phi / B}.
#' The exponential distribution (`alpha = 0`, `omega = 0`) has the single
#' rate `phi` and no density: the function then gives `Inf` at `phi` and 0
#' elsewhere.
#'
#' In survival terms, a population whose members each have a constant hazard
#' \eqn{\Lambda} has the decreasing population hazard of the Atropos
#' distribution. Van Valen (1973) used this argument for taxonomic
#' survivorship curves: "any combination of subgroups with unequal constant
#' extinction rates produces a concave resultant curve".
#'
#' @param lambda vector of rates.
#' @param log logical; if `TRUE`, the log density is returned.
#' @inheritParams Atropos
#'
#' @return The density of \eqn{\Lambda}; the arguments are recycled. Invalid
#'   parameters give `NaN` with a warning.
#'
#' @references
#' Baker, R. (2014). Properties and applications of some distributions
#' derived from Frullani's integral. arXiv:1408.3490.
#' \doi{10.48550/arXiv.1408.3490}
#'
#' Van Valen, L. (1973). A new evolutionary law. *Evolutionary Theory*, 1,
#' 1--30.
#'
#' @examples
#' lam <- seq(1, 15, length.out = 200)
#' plot(lam, atropos_rate_density(lam, alpha = 0.4, phi = 1, omega = 3),
#'      type = "l", xlab = "rate", ylab = "density")
#'
#' # the mixture reproduces the Atropos density
#' x <- 0.7
#' integrate(function(l) atropos_rate_density(l, 0.4, 1, 3) * l * exp(-l * x),
#'           1, Inf)$value
#' datropos(x, 0.4, 1, 3)
#' @export
atropos_rate_density <- function(lambda, alpha, phi, omega, log = FALSE) {
  a <- recycle(lambda, alpha, phi, omega)
  lambda <- a[[1L]]; alpha <- a[[2L]]; phi <- a[[3L]]; omega <- a[[4L]]
  st <- par_status(alpha, phi, omega)
  out <- rep(NA_real_, length(lambda))
  out[st$bad] <- NaN
  ok <- which(st$ok & !is.na(lambda))
  if (length(ok)) {
    out[ok] <- log_rate_density(lambda[ok], alpha[ok], phi[ok], omega[ok])
  }
  nan_warning(st$bad)
  if (log) out else exp(out)
}

log_rate_density <- function(l, a, p, o) {
  out <- rep(-Inf, length(l))
  expo <- a == 0 & o == 0
  out[expo & l == p] <- Inf
  # Gamma boundary: Lambda = phi / B, B ~ Beta(1 - alpha, alpha)
  g <- which(!expo & o == 0 & l > p)
  if (length(g)) {
    v <- p[g] / l[g]
    out[g] <- stats::dbeta(v, 1 - a[g], a[g], log = TRUE) + log(v) - log(l[g])
  }
  # Frullani boundary: log-uniform rate
  f <- which(a == 0 & o > 0 & l > p & l <= p + o)
  out[f] <- -log(l[f]) - log(log1p(o[f] / p[f]))
  # interior
  i <- which(a > 0 & o > 0 & l > p)
  if (length(i) == 0L) {
    return(out)
  }
  ai <- a[i]; pi <- p[i]; oi <- o[i]; li <- l[i]
  d <- li - pi
  inside <- li <= pi + oi
  num <- ai * log(d)
  # (d)^a - (d - o)^a = d^a (1 - (1 - o / d)^a)
  num[!inside] <- num[!inside] +
    log1mexp(-ai[!inside] * log1p(-oi[!inside] / d[!inside]))
  out[i] <- log_const(ai, pi, oi) - lgamma(1 + ai) - log(li) + num
  out
}
