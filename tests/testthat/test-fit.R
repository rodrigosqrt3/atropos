test_that("the fit reproduces Table 1 of Baker (2014)", {
  skip_if_not_installed("KMsurv")
  bfeed <- NULL
  utils::data("bfeed", package = "KMsurv", envir = environment())
  fit <- atropos_fit(bfeed$duration, bfeed$delta)

  # Baker: the Frullani exponential wins, -loglik 3406.36, with
  # b = phi = 0.0359083 and a = phi + omega = 0.108615.
  expect_equal(fit$model, "frullani")
  expect_equal(-fit$loglik, 3406.36, tolerance = 0.005 / 3406)
  est <- coef(fit)
  expect_equal(est[["phi"]], 0.0359083, tolerance = 1e-3)
  expect_equal(est[["phi"]] + est[["omega"]], 0.108615, tolerance = 1e-3)

  # Gamma 3409.27 (shape 0.992376, rate 0.0590219) and exponential 3409.29.
  m <- fit$models
  expect_equal(-m$loglik[m$model == "gamma"], 3409.27, tolerance = 0.005 / 3409)
  expect_equal(-m$loglik[m$model == "exponential"], 3409.29,
               tolerance = 0.005 / 3409)
  g <- atropos_fit(bfeed$duration, bfeed$delta, fixed = list(omega = 0))
  expect_equal(1 - coef(g)[["alpha"]], 0.992376, tolerance = 1e-3)
  expect_equal(coef(g)[["phi"]], 0.0590219, tolerance = 1e-3)

  # The free fit cannot beat the boundary: it drifts to alpha = 0.
  expect_lte(m$loglik[m$model == "atropos"],
             m$loglik[m$model == "frullani"] + 1e-6)
})

test_that("the fit recovers the parameters of a large simulated sample", {
  set.seed(101)
  x <- ratropos(4000, alpha = 0.4, phi = 1, omega = 9)
  fit <- atropos_fit(x)
  expect_equal(fit$model, "atropos")
  z <- (coef(fit) - c(0.4, 1, 9)) / fit$se
  expect_true(all(abs(z) < 4))
  expect_equal(fit$convergence, 0L)
})

test_that("the log-likelihood is the censored-data likelihood at the estimate", {
  set.seed(102)
  x <- ratropos(300, alpha = 0.3, phi = 2, omega = 20)
  cens <- 0.3
  status <- as.numeric(x <= cens)
  y <- pmin(x, cens)
  fit <- atropos_fit(y, status)
  p <- coef(fit)
  ll <- sum(datropos(y[status == 1], p[1], p[2], p[3], log = TRUE)) +
    sum(patropos(y[status == 0], p[1], p[2], p[3], lower.tail = FALSE,
                 log.p = TRUE))
  expect_equal(fit$loglik, ll, tolerance = 1e-10)
  expect_equal(fit$events, sum(status))
  # and no other point near the estimate is better
  expect_true(all(vapply(1:20, function(i) {
    q <- p * exp(stats::rnorm(3, sd = 0.01))
    -atropos_nll(q[[1]], q[[2]], q[[3]], cens_from_x(y, status)) <= fit$loglik + 1e-8
  }, logical(1))))
})

test_that("Gamma data select the Gamma boundary, with the Gamma MLE", {
  set.seed(103)
  y <- stats::rgamma(800, shape = 0.6, rate = 2)
  fit <- atropos_fit(y)
  expect_equal(fit$model, "gamma")
  expect_true(is.na(fit$se[["omega"]]))

  # Gamma MLE computed directly, shape restricted to (0, 1].
  nll <- function(p) -sum(stats::dgamma(y, stats::plogis(p[1]), exp(p[2]),
                                        log = TRUE))
  o <- stats::optim(c(0, 0), nll, method = "BFGS", control = list(reltol = 1e-14))
  expect_equal(fit$loglik, -o$value, tolerance = 1e-7)
  expect_equal(1 - coef(fit)[["alpha"]], stats::plogis(o$par[1]),
               tolerance = 1e-4)
  expect_equal(coef(fit)[["phi"]], exp(o$par[2]), tolerance = 1e-4)
})

test_that("the exponential corner has the closed-form censored MLE", {
  set.seed(104)
  y <- stats::rexp(500, rate = 2)
  status <- as.numeric(y < 1.5)
  y <- pmin(y, 1.5)
  fit <- atropos_fit(y, status, fixed = list(alpha = 0, omega = 0))
  expect_equal(fit$model, "exponential")
  expect_equal(coef(fit)[["phi"]], sum(status) / sum(y))
  expect_equal(fit$se[["phi"]], coef(fit)[["phi"]] / sqrt(sum(status)))
  expect_equal(fit$df, 1)
})

test_that("fixed parameters are held and boundaries skipped as documented", {
  set.seed(105)
  x <- ratropos(400, alpha = 0.6, phi = 0, omega = 5)
  fit <- atropos_fit(x, fixed = list(phi = 0))
  expect_equal(coef(fit)[["phi"]], 0)
  expect_equal(fit$df, 2)
  expect_equal(fit$models$model, "atropos")
  expect_true(all(is.finite(fit$se[c("alpha", "omega")])))

  fr <- atropos_fit(x + 0.01, fixed = list(alpha = 0))
  expect_equal(coef(fr)[["alpha"]], 0)
  expect_equal(nrow(fr$models), 1L)

  nb <- atropos_fit(x + 0.01, boundaries = FALSE)
  expect_equal(nb$models$model, "atropos")
})

test_that("the methods work with the stats generics", {
  set.seed(106)
  x <- ratropos(200, alpha = 0.5, phi = 1, omega = 4)
  fit <- atropos_fit(x, boundaries = FALSE)
  expect_named(coef(fit), c("alpha", "phi", "omega"))
  expect_equal(dim(vcov(fit)), c(3L, 3L))
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), 3)
  expect_equal(nobs(fit), 200L)
  expect_equal(AIC(fit), 6 - 2 * fit$loglik)
  expect_equal(BIC(fit), 3 * log(200) - 2 * fit$loglik)
  expect_output(print(fit), "Atropos maximum likelihood fit")
  censored <- atropos_fit(pmin(x, 1), as.numeric(x <= 1), boundaries = FALSE)
  expect_output(print(censored), "censored")
})

test_that("bad arguments are rejected", {
  expect_error(atropos_fit(c(1, -1, 2)), "positive")
  expect_error(atropos_fit(c(1, NA, 2)), "positive")
  expect_error(atropos_fit("a"), "positive")
  expect_error(atropos_fit(1:3, status = c(1, 2, 1)), "status")
  expect_error(atropos_fit(1:3, status = c(1, 1)), "status")
  expect_error(atropos_fit(1:3, status = c(1, 0, 0)), "two uncensored")
  expect_error(atropos_fit(1:3, fixed = list(beta = 1)), "named list")
  expect_error(atropos_fit(1:3, fixed = list(1)), "named list")
  expect_error(atropos_fit(1:3, fixed = list(alpha = c(0.1, 0.2))), "single")
  expect_error(atropos_fit(1:3, fixed = list(alpha = 1)), "parameter space")
  expect_error(atropos_fit(1:3, fixed = list(alpha = 0, phi = 0)),
               "parameter space")
  expect_error(atropos_fit(1:3, fixed = list(alpha = 0.2, phi = 1, omega = 1)),
               "free")
})

test_that("one free parameter and fixed rates work", {
  set.seed(107)
  x <- ratropos(300, alpha = 0.3, phi = 1, omega = 2)
  f1 <- atropos_fit(x, fixed = list(alpha = 0.3, omega = 2))
  expect_equal(f1$df, 1)
  expect_lt(abs(coef(f1)[["phi"]] - 1) / f1$se[["phi"]], 4)
  f2 <- atropos_fit(x, fixed = list(phi = 1))
  expect_equal(coef(f2)[["phi"]], 1)
  expect_setequal(f2$models$model, c("atropos", "gamma", "frullani"))
  f3 <- atropos_fit(x, fixed = list(phi = 1, omega = 2))
  expect_lt(abs(coef(f3)[["alpha"]] - 0.3) / f3$se[["alpha"]], 4)
  f4 <- atropos_fit(x, fixed = list(omega = 2))
  expect_equal(coef(f4)[["omega"]], 2)
  expect_output(print(atropos_fit(x)), "Models compared")
})

test_that("Surv() responses of every supported type give their likelihood", {
  skip_if_not_installed("survival")
  set.seed(108)
  x <- ratropos(300, alpha = 0.4, phi = 1, omega = 5)
  p <- c(0.4, 1, 5)

  # right censoring: the same as x with status
  st <- as.numeric(x <= 1)
  a <- atropos_fit(pmin(x, 1), st)
  b <- atropos_fit(survival::Surv(pmin(x, 1), st))
  expect_equal(coef(a), coef(b))
  expect_equal(a$loglik, b$loglik)

  # mixed exact, right, left and interval censoring (type "interval")
  lo <- floor(x)
  code <- rep(c(1L, 0L, 2L, 3L), length.out = 300)
  t1 <- ifelse(code == 1L, x, ifelse(code == 2L, lo + 1, lo))
  t2 <- ifelse(code == 3L, lo + 1, NA)
  y <- survival::Surv(t1, t2, code, type = "interval")
  ll <- function(p) {
    sum(datropos(t1[code == 1], p[1], p[2], p[3], log = TRUE)) +
      sum(patropos(t1[code == 0], p[1], p[2], p[3], lower.tail = FALSE,
                   log.p = TRUE)) +
      sum(patropos(t1[code == 2], p[1], p[2], p[3], log.p = TRUE)) +
      sum(log(patropos(t2[code == 3], p[1], p[2], p[3]) -
                patropos(t1[code == 3], p[1], p[2], p[3])))
  }
  cens <- cens_from_surv(y)
  expect_equal(-atropos_nll(p[1], p[2], p[3], cens), ll(p))
  fit <- atropos_fit(y)
  expect_equal(fit$loglik, ll(coef(fit)), tolerance = 1e-10)
  expect_equal(fit$events, sum(code == 1))
  expect_output(print(fit), "75 interval-censored")

  # left censoring (type "left")
  yl <- survival::Surv(pmax(x, 0.2), as.numeric(x > 0.2), type = "left")
  cl <- cens_from_surv(yl)
  expect_equal(sort(unique(cl$code)), c(1L, 2L))
  expect_equal(-atropos_nll(p[1], p[2], p[3], cl),
               sum(datropos(x[x > 0.2], p[1], p[2], p[3], log = TRUE)) +
                 sum(x <= 0.2) * patropos(0.2, p[1], p[2], p[3], log.p = TRUE))
})

test_that("interval probabilities are accurate in both tails", {
  # far upper tail: differences of survival probabilities near 1e-200
  l <- 400; u <- 401
  lp <- log_interval_prob(l, u, 0.4, 1, 3)
  ref <- log(stats::integrate(function(x) datropos(x, 0.4, 1, 3) * exp(400),
                              l, u, rel.tol = 1e-12)$value) - 400
  expect_equal(lp, ref, tolerance = 1e-9)
  # far lower tail and a zero lower limit
  lp2 <- log_interval_prob(1e-12, 2e-12, 0.4, 1, 3)
  ref2 <- log(patropos(2e-12, 0.4, 1, 3) - patropos(1e-12, 0.4, 1, 3))
  expect_equal(lp2, ref2, tolerance = 1e-9)
  expect_equal(log_interval_prob(0, 2, 0.4, 1, 3),
               patropos(2, 0.4, 1, 3, log.p = TRUE))
  expect_equal(log_interval_prob(2, Inf, 0.4, 1, 3),
               patropos(2, 0.4, 1, 3, lower.tail = FALSE, log.p = TRUE))
})

test_that("interval data with exact zero lower limits are accepted", {
  skip_if_not_installed("survival")
  set.seed(109)
  x <- ratropos(200, alpha = 0.6, phi = 0.5, omega = 4)
  hi <- ceiling(x)
  y <- survival::Surv(rep(0, 200), hi, type = "interval2")
  fit <- atropos_fit(y, boundaries = FALSE)
  expect_true(is.finite(fit$loglik))
  expect_equal(fit$events, 0L)
  expect_error(atropos_fit(y, status = rep(1, 200)), "only with a numeric")
  expect_error(atropos_fit(survival::Surv(c(-1, 1), c(1, 2), type = "interval2")),
               "positive")
  expect_error(atropos_fit(survival::Surv(1:3, 2:4, c(1, 0, 1))),
               "not supported")
})

test_that("standard errors are NA when the information is not positive", {
  # a Frullani fit to strongly heavy-tailed data: omega runs off to a very
  # large value, where the inverted Hessian has a non-positive diagonal
  set.seed(7)
  x <- ratropos(20, 0.9, 1, 9)
  fit <- atropos_fit(x, fixed = list(alpha = 0), boundaries = FALSE)
  expect_identical(fit$model, "frullani")
  expect_gt(fit$estimate[["omega"]], 1e6)
  expect_true(all(is.na(fit$se)))
  expect_true(all(is.na(fit$vcov)))
})
