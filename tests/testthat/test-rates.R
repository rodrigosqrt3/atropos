mix_density <- function(x, a, p, o) {
  # integrate w(lambda) lambda exp(-lambda x) over (p, p + o] and beyond,
  # the second piece on a log scale
  g <- function(l) atropos_rate_density(l, a, p, o) * l * exp(-l * x)
  b <- p + o
  v1 <- if (o > 0) stats::integrate(g, p, b, rel.tol = 1e-11)$value else 0
  v2 <- stats::integrate(function(u) g(b + exp(u)) * exp(u), -50, 60,
                         rel.tol = 1e-11, subdivisions = 5000L)$value
  v1 + v2
}

test_that("the rate mixture reproduces the Atropos density", {
  pars <- list(c(0.4, 1, 3), c(0.1, 0.5, 20), c(0.9, 2, 1), c(0.5, 0, 2),
               c(0, 1, 4), c(0.6, 2, 0))
  for (p in pars) {
    for (x in c(0.05, 0.5, 3)) {
      expect_equal(mix_density(x, p[1], p[2], p[3]),
                   datropos(x, p[1], p[2], p[3]), tolerance = 1e-8,
                   label = paste(c(p, x), collapse = ","))
    }
  }
})

test_that("the rate density integrates to one and is zero below phi", {
  for (p in list(c(0.4, 1, 3), c(0.5, 0, 2), c(0, 1, 4), c(0.6, 2, 0))) {
    b <- p[2] + p[3]
    w <- function(l) atropos_rate_density(l, p[1], p[2], p[3])
    tot <- (if (p[3] > 0) stats::integrate(w, p[2], b)$value else 0) +
      stats::integrate(function(u) w(b + exp(u)) * exp(u), -50, 200,
                       rel.tol = 1e-10, subdivisions = 5000L)$value
    expect_equal(tot, 1, tolerance = 1e-6, label = paste(p, collapse = ","))
    expect_equal(w(p[2] * 0.99), 0)
  }
})

test_that("Lambda = T / B with B ~ Beta(1 - alpha, alpha)", {
  set.seed(301)
  a <- 0.4; p <- 1; o <- 3
  lam <- latent_rate(stats::runif(2e5), a, p, o) / stats::rbeta(2e5, 1 - a, a)
  cdf <- function(q) vapply(q, function(qq) {
    stats::integrate(function(l) atropos_rate_density(l, a, p, o), p, qq,
                     rel.tol = 1e-10)$value
  }, numeric(1))
  qs <- c(1.5, 3, 4, 8, 30)
  expect_equal(vapply(qs, function(q) mean(lam <= q), numeric(1)), cdf(qs),
               tolerance = 0.01)
  # and the survival function is the Laplace transform of Lambda
  expect_equal(mean(exp(-lam * 0.5)),
               patropos(0.5, a, p, o, lower.tail = FALSE), tolerance = 0.01)
})

test_that("boundary cases are the documented laws", {
  # Frullani: log-uniform on (phi, phi + omega)
  l <- c(1.5, 3, 4.9)
  expect_equal(atropos_rate_density(l, 0, 1, 4), 1 / (l * log(5)))
  expect_equal(atropos_rate_density(6, 0, 1, 4), 0)
  # Gamma: phi / B
  v <- 2 / l
  expect_equal(atropos_rate_density(l + 1, 0.6, 2, 0),
               stats::dbeta(2 / (l + 1), 0.4, 0.6) * 2 / (l + 1)^2)
  # exponential: a single rate
  expect_equal(atropos_rate_density(c(1, 2, 3), 0, 2, 0), c(0, Inf, 0))
  # far tail: lambda^(alpha - 2)
  big <- 1e8
  ratio <- atropos_rate_density(big * 10, 0.4, 1, 3) /
    atropos_rate_density(big, 0.4, 1, 3)
  expect_equal(ratio, 10^(0.4 - 2), tolerance = 1e-6)
})

test_that("arguments are handled as in the d functions", {
  expect_equal(atropos_rate_density(2, 0.4, 1, 3, log = TRUE),
               log(atropos_rate_density(2, 0.4, 1, 3)))
  expect_equal(atropos_rate_density(c(NA, 2), 0.4, 1, 3)[1], NA_real_)
  expect_warning(r <- atropos_rate_density(2, 1.2, 1, 3), "NaN")
  expect_true(is.nan(r))
  expect_length(atropos_rate_density(numeric(0), 0.4, 1, 3), 0)
})
