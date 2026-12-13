# Parameter triples (alpha, phi, omega) covering the interior, both limits,
# the heavy-tailed boundary phi = 0 and numerically awkward corners
grid <- list(
  c(0.4, 1, 3), c(0.9, 1, 0.01), c(0.05, 2, 5), c(0.5, 0, 2), c(0, 1, 3),
  c(1e-6, 1, 3), c(0.3, 1, 1e-7), c(0.99, 1, 50), c(0.2, 1, 1e4),
  c(1e-3, 0.5, 1e-3), c(0.7, 0, 0.1)
)

# Independent reference: the Gamma-mixture representation,
# P(X > x) = int_0^1 Q(1 - alpha, T(u) x) du with T(u)^alpha uniform
# (Baker 2014, Section 2.2, with a Gamma parent of shape 1 - alpha)
ref_tail <- function(x, a, ph, om, lower = FALSE) {
  vapply(x, function(xx) {
    stats::integrate(function(u) {
      stats::pgamma(latent_rate(u, a, ph, om) * xx, 1 - a,
                    lower.tail = lower)
    }, 0, 1, rel.tol = 1e-13, abs.tol = 0, subdivisions = 5000L)$value
  }, numeric(1))
}

test_that("the density is the defining formula", {
  a <- 0.4; ph <- 1; om <- 3; x <- c(0.2, 2, 7)
  f <- a / (gamma(1 - a) * ((ph + om)^a - ph^a)) *
    (exp(-ph * x) - exp(-(ph + om) * x)) / x^(1 + a)
  expect_equal(datropos(x, a, ph, om), f, tolerance = 1e-14)
  expect_equal(datropos(x, a, ph, om, log = TRUE), log(f), tolerance = 1e-14)
  # phi = 0
  f0 <- 0.5 / (gamma(0.5) * 2^0.5) * (1 - exp(-2 * x)) / x^1.5
  expect_equal(datropos(x, 0.5, 0, 2), f0, tolerance = 1e-14)
})

test_that("the density integrates to one", {
  for (p in grid) {
    g <- function(t) exp(datropos(exp(t), p[1], p[2], p[3], log = TRUE) + t)
    br <- c(-50, -20, -5, 0, 2, 5, 700)
    # the mass below exp(-50) is added from patropos(): with alpha near 1,
    # F(x) is close to x^(1 - alpha) and that mass is not negligible
    tot <- sum(vapply(1:6, function(j) {
      stats::integrate(g, br[j], br[j + 1L], rel.tol = 1e-12,
                       abs.tol = 1e-15)$value
    }, numeric(1))) + patropos(exp(-50), p[1], p[2], p[3])
    expect_equal(tot, 1, tolerance = 1e-8, label = paste(p, collapse = ","))
  }
})

test_that("both tails agree with the Gamma-mixture representation", {
  x <- c(1e-6, 0.01, 0.5, 3, 30)
  for (p in grid) {
    lab <- paste(p, collapse = ",")
    expect_equal(patropos(x, p[1], p[2], p[3], lower.tail = FALSE),
                 ref_tail(x, p[1], p[2], p[3]), tolerance = 1e-9,
                 label = lab)
    xl <- c(1e-10, 1e-4, 0.05)
    expect_equal(patropos(xl, p[1], p[2], p[3]),
                 ref_tail(xl, p[1], p[2], p[3], lower = TRUE),
                 tolerance = 1e-10, label = lab)
  }
})

test_that("log probabilities are accurate far in both tails", {
  # S(x) ~ alpha e^(-phi x) x^(-1 - alpha) / (phi Gamma(k) D), x -> Inf
  a <- 0.4; ph <- 1; om <- 3
  d <- (ph + om)^a - ph^a
  x <- 2000
  approx <- log(a) - ph * x - (1 + a) * log(x) - log(ph * gamma(1 - a) * d)
  expect_equal(patropos(x, a, ph, om, lower.tail = FALSE, log.p = TRUE),
               approx, tolerance = 1e-5)
  # F(x) ~ alpha omega x^(1 - alpha) / (Gamma(2 - alpha) D), x -> 0
  x <- 1e-12
  approx <- log(a * om / (gamma(2 - a) * d)) + (1 - a) * log(x)
  expect_equal(patropos(x, a, ph, om, log.p = TRUE), approx,
               tolerance = 1e-9)
})

test_that("omega = 0 is the Gamma distribution and omega -> 0 tends to it", {
  x <- c(0.01, 0.5, 2, 10)
  expect_equal(datropos(x, 0.4, 2, 0), stats::dgamma(x, 0.6, rate = 2))
  expect_equal(patropos(x, 0.4, 2, 0), stats::pgamma(x, 0.6, rate = 2))
  expect_equal(qatropos(c(0.1, 0.9), 0.4, 2, 0),
               stats::qgamma(c(0.1, 0.9), 0.6, rate = 2))
  expect_equal(datropos(x, 0.4, 2, 1e-9), stats::dgamma(x, 0.6, rate = 2),
               tolerance = 1e-8)
  expect_equal(patropos(x, 0.4, 2, 1e-9), stats::pgamma(x, 0.6, rate = 2),
               tolerance = 1e-8)
  expect_equal(datropos(0, 0, 2, 0), 2)   # exponential at alpha = 0
})

test_that("alpha = 0 is the Frullani exponential distribution (Baker 2014)", {
  ph <- 1; om <- 3; b <- ph + om; x <- c(0.01, 0.5, 2, 10)
  # Baker (2014), equation 3 with an exponential parent
  g <- (exp(-ph * x) - exp(-b * x)) / (log(b / ph) * x)
  expect_equal(datropos(x, 0, ph, om), g, tolerance = 1e-14)
  # Baker (2014), equation 10: g(0) = (a - b) f(0 | 1) / log(a / b)
  expect_equal(datropos(0, 0, ph, om), om / log(b / ph))
  # continuity in alpha
  expect_equal(datropos(x, 1e-9, ph, om), g, tolerance = 1e-7)
  expect_equal(patropos(x, 1e-9, ph, om), patropos(x, 0, ph, om),
               tolerance = 1e-7)
})

test_that("Gamma bounds hold (G / (phi + omega) <= X <= G / phi)", {
  x <- c(0.001, 0.1, 1, 5, 20)
  for (p in grid[vapply(grid, function(p) p[2] > 0, logical(1))]) {
    k <- 1 - p[1]
    f <- patropos(x, p[1], p[2], p[3])
    expect_true(all(f <= stats::pgamma(x, k, rate = p[2] + p[3]) + 1e-12))
    expect_true(all(f >= stats::pgamma(x, k, rate = p[2]) - 1e-12))
  }
})

test_that("qatropos inverts patropos in both tails and on the log scale", {
  pr <- c(1e-12, 1e-4, 0.3, 0.5, 0.9, 1 - 1e-9)
  for (p in grid) {
    lab <- paste(p, collapse = ",")
    q <- qatropos(pr, p[1], p[2], p[3])
    ok <- q > 0 & is.finite(q)   # extreme quantiles may be outside doubles
    expect_equal(patropos(q[ok], p[1], p[2], p[3]), pr[ok],
                 tolerance = 1e-10, label = lab)
    qu <- qatropos(1e-100, p[1], p[2], p[3], lower.tail = FALSE)
    if (is.finite(qu)) {
      expect_equal(patropos(qu, p[1], p[2], p[3], lower.tail = FALSE),
                   1e-100, tolerance = 1e-10, label = lab)
    }
  }
  expect_equal(qatropos(log(0.3), 0.4, 1, 3, log.p = TRUE),
               qatropos(0.3, 0.4, 1, 3))
  expect_equal(qatropos(0.7, 0.4, 1, 3, lower.tail = FALSE),
               qatropos(0.3, 0.4, 1, 3))
  expect_equal(qatropos(c(0, 1), 0.4, 1, 3), c(0, Inf))
  expect_equal(qatropos(1e-300, 0.9, 1, 0.01), 0)   # below the double range
  expect_equal(qatropos(-800, 0.99, 1, 1, log.p = TRUE), 0)
  # above the double range: a power tail with a small alpha
  expect_equal(qatropos(-800, 0.01, 0, 1, lower.tail = FALSE, log.p = TRUE),
               Inf)
})

test_that("ratropos draws from the distribution", {
  set.seed(1)
  for (p in grid[c(1, 2, 4, 5, 7, 11)]) {
    x <- ratropos(5000, p[1], p[2], p[3])
    ks <- suppressWarnings(stats::ks.test(x, function(q) {
      patropos(q, p[1], p[2], p[3])
    }))
    expect_gt(ks$p.value, 0.001)
  }
  expect_length(ratropos(0, 0.4, 1, 3), 0)
  expect_length(ratropos(1:7, 0.4, 1, 3), 7)
  # the Gamma limit draws Gamma variables
  set.seed(2)
  x <- ratropos(5000, 0.4, 2, 0)
  expect_gt(stats::ks.test(x, "pgamma", 0.6, 2)$p.value, 0.001)
})

test_that("the density and the hazard decrease, and the hazard tends to phi", {
  x <- exp(seq(log(1e-4), log(50), length.out = 200))
  for (p in grid) {
    lab <- paste(p, collapse = ",")
    expect_true(all(diff(datropos(x, p[1], p[2], p[3])) <= 0), label = lab)
    h <- hatropos(x, p[1], p[2], p[3])
    expect_true(all(diff(h) <= 1e-9 * h[-1L]), label = lab)
    expect_equal(hatropos(Inf, p[1], p[2], p[3]), p[2])
  }
  expect_equal(hatropos(300, 0.4, 1, 3), 1, tolerance = 0.01)
  expect_equal(hatropos(c(0.5, 2), 0.4, 1, 3, log = TRUE),
               log(hatropos(c(0.5, 2), 0.4, 1, 3)))
})

test_that("tail asymptotics of the density", {
  a <- 0.4; ph <- 1; om <- 3; d <- (ph + om)^a - ph^a
  # x -> 0: f(x) ~ alpha omega x^-alpha / (Gamma(1 - alpha) D)
  x <- 1e-12
  expect_equal(datropos(x, a, ph, om),
               a * om * x^(-a) / (gamma(1 - a) * d), tolerance = 1e-9)
  # phi = 0, x -> Inf: P(X > x) ~ x^-alpha / (Gamma(1 - alpha) omega^alpha)
  x <- 1e8
  expect_equal(patropos(x, a, 0, om, lower.tail = FALSE),
               x^(-a) / (gamma(1 - a) * om^a), tolerance = 1e-6)
})

test_that("arguments are recycled and checked as in stats", {
  expect_equal(datropos(1:3, c(0.2, 0.4, 0.6), 1, 3),
               c(datropos(1, 0.2, 1, 3), datropos(2, 0.4, 1, 3),
                 datropos(3, 0.6, 1, 3)))
  expect_length(datropos(numeric(0), 0.4, 1, 3), 0)
  expect_equal(datropos(c(-1, Inf), 0.4, 1, 3), c(0, 0))
  expect_equal(datropos(0, 0.4, 1, 3), Inf)
  expect_equal(patropos(c(-1, 0, Inf), 0.4, 1, 3), c(0, 0, 1))
  expect_true(is.na(datropos(NA, 0.4, 1, 3)))
  expect_true(is.na(patropos(1, NA, 1, 3)))
  for (bad in list(c(1, 1, 3), c(-0.1, 1, 3), c(0.4, -1, 3), c(0.4, 1, -1),
                   c(0, 0, 3), c(0.4, 0, 0))) {
    expect_warning(v <- datropos(1, bad[1], bad[2], bad[3]), "NaNs")
    expect_true(is.nan(v))
    expect_warning(patropos(1, bad[1], bad[2], bad[3]), "NaNs")
    expect_warning(qatropos(0.5, bad[1], bad[2], bad[3]), "NaNs")
    expect_warning(ratropos(2, bad[1], bad[2], bad[3]), "NaNs")
    expect_warning(hatropos(1, bad[1], bad[2], bad[3]), "NaNs")
  }
  expect_warning(v <- qatropos(c(-0.1, 1.2), 0.4, 1, 3), "NaNs")
  expect_true(all(is.nan(v)))
  expect_error(ratropos(-1, 0.4, 1, 3), "invalid")
})

test_that("censored log-likelihoods reproduce Table 1 of Baker (2014)", {
  skip_if_not_installed("KMsurv")
  bfeed <- NULL
  utils::data("bfeed", package = "KMsurv", envir = environment())
  t <- bfeed$duration
  d <- bfeed$delta
  nll <- function(a, ph, om) {
    -sum(ifelse(d == 1, datropos(t, a, ph, om, log = TRUE),
                patropos(t, a, ph, om, lower.tail = FALSE, log.p = TRUE)))
  }
  # values printed in Table 1, at the printed estimates (rates b < a)
  expect_equal(round(nll(0, 0.0359083, 0.108615 - 0.0359083), 2), 3406.36)
  expect_equal(round(nll(1 - 0.992376, 0.0590219, 0), 2), 3409.27)
  expect_equal(round(nll(0, 0.0594826, 0), 2), 3409.29)
  # and the maximum of the Frullani exponential fit
  skip_on_cran()
  fit <- stats::optim(log(c(0.04, 0.07)),
                      function(p) nll(0, exp(p[1]), exp(p[2])),
                      control = list(reltol = 1e-14, maxit = 5000))
  expect_equal(round(fit$value, 2), 3406.36)
  expect_equal(exp(fit$par[1]), 0.0359083, tolerance = 1e-3)
  expect_equal(sum(exp(fit$par)), 0.108615, tolerance = 1e-3)
})

test_that("E1 and the Frullani closed forms are accurate", {
  z <- c(1e-10, 1e-3, 0.3, 1, 1.001, 2, 10, 50, 300)
  ref <- vapply(z, function(zz) {
    # E1(z) = int_0^Inf exp(-z exp(u)) du
    log(stats::integrate(function(u) exp(-zz * expm1(u)), 0, Inf,
                         rel.tol = 1e-12, subdivisions = 2000L)$value) - zz
  }, numeric(1))
  expect_equal(log_e1(z), ref, tolerance = 1e-13)
  x <- c(1e-6, 0.01, 0.5, 1, 3, 10, 50, 200)
  for (p in list(c(1, 4), c(0.02, 0.5), c(1, 1e-2), c(1e-3, 10))) {
    s_ref <- vapply(x, function(xx) log_surv_integral(xx, 0, p[1], p[2]),
                    numeric(1))
    f_ref <- vapply(x, function(xx) log_cdf_mixture(xx, 0, p[1], p[2]),
                    numeric(1))
    expect_equal(log_surv_frullani(x, p[1], p[2]), s_ref, tolerance = 1e-12)
    expect_equal(log_cdf_frullani(x, p[1], p[2]), f_ref, tolerance = 1e-12)
  }
  # a tiny relative width leaves the closed form to integration
  expect_true(is.na(log_surv_frullani(50, 1, 1e-8)))
  expect_equal(patropos(50, 0, 1, 1e-8, lower.tail = FALSE, log.p = TRUE),
               log_surv_integral(50, 0, 1, 1e-8), tolerance = 1e-10)
})

test_that("the Gauss-Legendre mixture rule matches adaptive integration", {
  x <- c(1e-8, 1e-3, 0.1, 1, 5, 20, 100)
  for (p in list(c(1.5e-6, 1e-6, 0.66), c(0.4, 1, 3), c(1e-3, 1, 1e-4),
                 c(0.9, 0.02, 1e-4), c(0, 1, 4))) {
    s <- log_tail_gl(x, p[1], p[2], p[3], upper = TRUE)
    f <- log_tail_gl(x, p[1], p[2], p[3], upper = FALSE)
    s_ref <- vapply(x, function(xx) log_surv_integral(xx, p[1], p[2], p[3]),
                    numeric(1))
    f_ref <- vapply(x, function(xx) log_cdf_mixture(xx, p[1], p[2], p[3]),
                    numeric(1))
    ok <- !is.na(s)
    expect_equal(s[ok], s_ref[ok], tolerance = 1e-11)
    expect_equal(f[!is.na(f)], f_ref[!is.na(f)], tolerance = 1e-11)
  }
  # the rule declines far tails, which then use adaptive integration
  expect_true(is.na(log_tail_gl(1000, 0.4, 1, 3, upper = TRUE)))
  # near the Gamma limit the two tails add to one
  q <- qatropos(0.5, 0.3, 1, 1e-7)
  expect_equal(exp(log_tail_gl(q, 0.3, 1, 1e-7, TRUE)) +
                 exp(log_tail_gl(q, 0.3, 1, 1e-7, FALSE)), 1, tolerance = 1e-14)
  expect_equal(nrow(gauss_legendre(5)$x |> as.matrix()), 5L)
  expect_equal(sum(gl_nodes(48L)$w), 2)
})

test_that("tiny alpha keeps the distribution function accurate", {
  # phi = 0: P(X <= x) = alpha Ein(omega x) / Gamma(1 - alpha) + O(alpha^2),
  # with Ein(1) = int_0^1 (1 - exp(-t)) / t dt = 0.7965995992970531
  expect_equal(patropos(1, 1e-8, 0, 1), 1e-8 * 0.7965995992970531,
               tolerance = 1e-7)
  # the closed form fails there; the phi = 0 integral agrees with it where
  # it does not
  expect_true(is.na(log_cdf_closed(1, 1e-8, 0, 1)))
  x <- c(1e-6, 0.01, 1, 30, 1e4)
  expect_equal(log_cdf_phi0(x, 0.3, 2), log_cdf_closed(x, 0.3, 0, 2),
               tolerance = 1e-12)
  expect_equal(log_cdf_phi0(1e300, 0.5, 1e300), 0)
  v <- patropos(10^seq(-10, 10), 1e-8, 0, 1)
  expect_true(all(diff(v) > 0))
  # phi > 0: when the closed form and the Gauss-Legendre rule both decline,
  # the mixture integral is used; check it against the density
  expect_true(is.na(log_cdf_closed(0.01, 1e-8, 1, 1e8)))
  expect_true(is.na(log_tail_gl(0.01, 1e-8, 1, 1e8, upper = FALSE)))
  ref <- stats::integrate(function(s) {
    exp(s + datropos(exp(s), 1e-8, 1, 1e8, log = TRUE))
  }, -700, log(0.01), rel.tol = 1e-12, subdivisions = 5000L)$value
  expect_equal(patropos(0.01, 1e-8, 1, 1e8), ref, tolerance = 1e-10)
})
