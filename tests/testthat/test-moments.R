grid_m <- list(
  c(0.4, 1, 3), c(0.9, 1, 0.01), c(0.05, 2, 5), c(0, 1, 3), c(0.4, 2, 0),
  c(0.3, 1, 1e-7), c(0.99, 1, 50)
)

# Numerical integral of h(x) f(x) on the log scale above exp(-50); the part
# below is added with f(x) ~ C x^-alpha near zero (C = f(x) x^alpha), since
# with alpha near 1 the mass near zero is not negligible
num_int <- function(lh, r0, a, ph, om) {
  # lh(t) is log h(exp(t))
  g <- function(t) exp(datropos(exp(t), a, ph, om, log = TRUE) + t + lh(t))
  br <- c(-50, -20, -5, 0, 2, 5, 700)
  eps <- exp(-50)
  cc <- datropos(eps, a, ph, om) * eps^a
  sum(vapply(1:6, function(j) {
    stats::integrate(g, br[j], br[j + 1L], rel.tol = 1e-12, abs.tol = 1e-15)$value
  }, numeric(1))) + cc * eps^(r0 + 1 - a) / (r0 + 1 - a)
}
num_moment <- function(r, a, ph, om) {
  num_int(function(t) r * t, r, a, ph, om)
}

test_that("moments agree with numerical integration", {
  for (p in grid_m) {
    for (r in c(-0.3, p[1], 0.5, 1, 2, 3)) {
      if (r <= -(1 - p[1])) next
      expect_equal(atropos_moment(r, p[1], p[2], p[3]),
                   num_moment(r, p[1], p[2], p[3]), tolerance = 1e-8,
                   label = paste(c(r, p), collapse = ","))
    }
  }
  # phi = 0: only orders below alpha
  expect_equal(atropos_moment(0.2, 0.5, 0, 2), num_moment(0.2, 0.5, 0, 2),
               tolerance = 1e-8)
})

test_that("the mean and second moment have the closed forms of the draft", {
  a <- 0.4; ph <- 1; om <- 3; b <- ph + om; d <- b^a - ph^a
  expect_equal(atropos_mean(a, ph, om), a * (ph^(a - 1) - b^(a - 1)) / d)
  expect_equal(atropos_moment(2, a, ph, om),
               a * (1 - a) * (ph^(a - 2) - b^(a - 2)) / d)
  expect_equal(atropos_var(a, ph, om),
               a * (1 - a) * (ph^(a - 2) - b^(a - 2)) / d -
                 (a * (ph^(a - 1) - b^(a - 1)) / d)^2)
})

test_that("alpha = 0 moments follow equation 8 of Baker (2014)", {
  # exponential parent: mu_r(1) = Gamma(1 + r); rates phi < phi + omega
  ph <- 1; om <- 3; b <- ph + om
  for (r in c(-0.5, 0.5, 1, 2)) {
    expect_equal(atropos_moment(r, 0, ph, om),
                 (ph^(-r) - b^(-r)) * gamma(1 + r) / (r * log(b / ph)))
  }
  expect_equal(atropos_moment(1, 1e-9, ph, om), atropos_moment(1, 0, ph, om),
               tolerance = 1e-7)
})

test_that("infinite moments are Inf", {
  expect_equal(atropos_moment(c(0.5, 1), 0.5, 0, 2), c(Inf, Inf))
  expect_equal(atropos_moment(-0.7, 0.4, 1, 3), Inf)
  expect_equal(atropos_mean(0.4, 0, 3), Inf)
  expect_equal(atropos_var(0.4, 0, 3), Inf)
  expect_equal(atropos_moment(0, 0.4, 1, 3), 1)
})

test_that("shape coefficients do not depend on phi and match simulation", {
  expect_equal(atropos_skewness(0.4, 1, 3), atropos_skewness(0.4, 5, 15))
  expect_equal(atropos_kurtosis(0.4, 1, 3), atropos_kurtosis(0.4, 5, 15))
  # Gamma limit
  expect_equal(atropos_skewness(0.4, 2, 0), 2 / sqrt(0.6))
  expect_equal(atropos_kurtosis(0.4, 2, 0), 3 + 6 / 0.6)
  set.seed(3)
  x <- ratropos(4e5, 0.3, 1, 2)
  expect_equal(mean(x), atropos_mean(0.3, 1, 2), tolerance = 0.01)
  expect_equal(stats::var(x), atropos_var(0.3, 1, 2), tolerance = 0.02)
})

test_that("the Laplace transform agrees with numerical integration", {
  for (p in grid_m) {
    for (s in c(0.5, 3)) {
      num <- num_int(function(t) -s * exp(t), 0, p[1], p[2], p[3])
      expect_equal(atropos_laplace(s, p[1], p[2], p[3]), num,
                   tolerance = 1e-8, label = paste(c(s, p), collapse = ","))
    }
  }
})

test_that("the moment-generating function and its domain", {
  # Baker (2014), Section 2.1: log((a - s) / (b - s)) / log(a / b), a > b rates
  ph <- 1; om <- 3; b <- ph + om; t <- c(-2, 0.5, 0.9)
  expect_equal(atropos_mgf(t, 0, ph, om),
               log((b - t) / (ph - t)) / log(b / ph))
  expect_equal(atropos_mgf(c(1, 2), 0.4, 1, 3), c(Inf, Inf))
  expect_equal(atropos_mgf(0.5, 0.4, 2, 0), (2 / 1.5)^0.6)
  expect_equal(atropos_laplace(0, 0.4, 1, 3), 1)
  expect_equal(atropos_laplace(2, 0.5, 0, 2), (4^0.5 - 2^0.5) / 2^0.5)
  # derivative at zero is the mean
  h <- 1e-6
  expect_equal((atropos_mgf(h, 0.4, 1, 3) - atropos_mgf(-h, 0.4, 1, 3)) /
                 (2 * h), atropos_mean(0.4, 1, 3), tolerance = 1e-6)
})

test_that("moment functions check their arguments", {
  expect_warning(v <- atropos_moment(1, 1, 1, 3), "NaNs")
  expect_true(is.nan(v))
  expect_warning(atropos_var(0.4, -1, 3), "NaNs")
  expect_warning(atropos_laplace(1, 0.4, 0, 0), "NaNs")
  expect_true(is.na(atropos_moment(NA, 0.4, 1, 3)))
})
