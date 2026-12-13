sim_reg <- function(n, beta, alpha, psi, seed) {
  set.seed(seed)
  z <- stats::runif(n, -1, 1)
  mu <- exp(beta[1] + beta[2] * z)
  phi <- atropos_mean(alpha, 1, psi) / mu
  data.frame(y = ratropos(n, alpha, phi, psi * phi), z = z, mu = mu)
}

test_that("the regression recovers the parameters of a large sample", {
  d <- sim_reg(3000, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 201)
  fit <- atropos_reg(y ~ z, data = d)
  expect_equal(fit$model, "atropos")
  est <- c(coef(fit), fit$shape)
  se <- sqrt(diag(vcov(fit)))[names(est)]
  expect_true(all(abs((est - c(0.2, 0.5, 0.4, 4)) / se) < 4))
  expect_equal(fit$convergence, 0L)
})

test_that("the mean parametrisation gives the requested mean", {
  m <- function(a, s) a * (1 - (1 + s)^(a - 1)) / ((1 + s)^a - 1)
  for (a in c(0.1, 0.4, 0.9)) for (s in c(0.2, 3, 50)) {
    expect_equal(atropos_mean(a, 1, s), m(a, s))
  }
  d <- sim_reg(200, c(0.1, -0.3), alpha = 0.5, psi = 2, seed = 202)
  fit <- atropos_reg(y ~ z, data = d)
  pr <- reg_par(fit, fitted(fit))
  expect_equal(atropos_mean(pr$alpha, pr$phi, pr$omega), unname(fitted(fit)))
})

test_that("an intercept-only regression is the fit without covariates", {
  d <- sim_reg(400, c(0.3, 0), alpha = 0.5, psi = 6, seed = 203)
  r <- atropos_reg(y ~ 1, data = d)
  f <- atropos_fit(d$y)
  expect_equal(r$loglik, f$loglik, tolerance = 1e-6)
  expect_equal(r$model, f$model)
  expect_equal(unname(exp(coef(r))),
               atropos_mean(coef(f)[["alpha"]], coef(f)[["phi"]],
                            coef(f)[["omega"]]), tolerance = 1e-4)
})

test_that("the Gamma boundary gives the Gamma GLM coefficients", {
  set.seed(204)
  z <- stats::runif(500, -1, 1)
  mu <- exp(0.2 + 0.5 * z)
  y <- stats::rgamma(500, shape = 0.7, rate = 0.7 / mu)
  fit <- atropos_reg(y ~ z, fixed = list(psi = 0))
  expect_equal(fit$model, "gamma")
  g <- stats::glm(y ~ z, family = stats::Gamma(link = "log"),
                  control = list(epsilon = 1e-12))
  # the ML coefficients of a Gamma regression do not depend on the shape
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-4)
  nll <- function(p) -sum(stats::dgamma(y, stats::plogis(p[1]),
                                        stats::plogis(p[1]) / exp(p[2] + p[3] * z),
                                        log = TRUE))
  o <- stats::optim(c(0, coef(g)), nll, method = "BFGS",
                    control = list(reltol = 1e-14))
  expect_equal(fit$loglik, -o$value, tolerance = 1e-7)
  expect_equal(1 - fit$shape[["alpha"]], stats::plogis(o$par[1]),
               tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("the exponential corner matches survreg with censoring", {
  skip_if_not_installed("survival")
  set.seed(205)
  z <- stats::runif(400)
  t <- stats::rexp(400, rate = exp(-(0.5 + z)))
  d <- data.frame(time = pmin(t, 4), status = as.numeric(t <= 4), z = z)
  fit <- atropos_reg(survival::Surv(time, status) ~ z, data = d,
                     fixed = list(alpha = 0, psi = 0))
  sr <- survival::survreg(survival::Surv(time, status) ~ z, data = d,
                          dist = "exponential")
  expect_equal(unname(coef(fit)), unname(coef(sr)), tolerance = 1e-5)
  expect_equal(fit$loglik, as.numeric(logLik(sr)), tolerance = 1e-8)
  expect_equal(fit$events, sum(d$status))
})

test_that("predict gives means, quantiles, survival and density", {
  d <- sim_reg(300, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 206)
  fit <- atropos_reg(y ~ z, data = d)
  expect_equal(predict(fit), fitted(fit))
  expect_equal(predict(fit, type = "link"), log(fitted(fit)))
  nd <- data.frame(z = c(-1, 0, 1))
  mu <- predict(fit, nd)
  expect_equal(mu, exp(coef(fit)[1] + coef(fit)[2] * nd$z),
               ignore_attr = TRUE)
  pr <- reg_par(fit, mu)
  q <- predict(fit, nd, type = "quantile", p = c(0.1, 0.9))
  expect_equal(dim(q), c(3L, 2L))
  expect_equal(q[, 2], qatropos(0.9, pr$alpha, pr$phi, pr$omega),
               ignore_attr = TRUE)
  expect_equal(predict(fit, nd, type = "quantile"),
               qatropos(0.5, pr$alpha, pr$phi, pr$omega))
  expect_equal(predict(fit, nd, type = "survival", times = 1),
               patropos(1, pr$alpha, pr$phi, pr$omega, lower.tail = FALSE))
  expect_equal(predict(fit, nd, type = "density", times = 2),
               datropos(2, pr$alpha, pr$phi, pr$omega))
  # quantiles are proportional to the mean
  expect_equal(q[, 1] / mu, rep(q[1, 1] / mu[1], 3), ignore_attr = TRUE)
  expect_error(predict(fit, nd, type = "survival"), "times")
  expect_error(predict(fit, nd, type = "quantile", p = NULL), "'p'")
})

test_that("factors and newdata work as in lm", {
  d <- sim_reg(300, c(0.2, 0), alpha = 0.4, psi = 4, seed = 207)
  d$g <- factor(rep(c("a", "b", "c"), length.out = 300))
  fit <- atropos_reg(y ~ g, data = d)
  expect_named(coef(fit), c("(Intercept)", "gb", "gc"))
  nd <- data.frame(g = factor("c", levels = c("a", "b", "c")))
  expect_equal(predict(fit, nd), exp(sum(coef(fit)[c(1, 3)])),
               ignore_attr = TRUE)
  fit2 <- atropos_reg(y ~ z, data = d, subset = g != "a")
  expect_equal(nobs(fit2), sum(d$g != "a"))
  d$z[1] <- NA
  fit3 <- atropos_reg(y ~ z, data = d)
  expect_equal(nobs(fit3), 299L)
})

test_that("residuals are Cox-Snell and quantile residuals", {
  skip_if_not_installed("survival")
  d <- sim_reg(300, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 208)
  d$status <- as.numeric(d$y <= 2)
  d$time <- pmin(d$y, 2)
  fit <- atropos_reg(survival::Surv(time, status) ~ z, data = d)
  pr <- reg_par(fit, fitted(fit))
  cs <- residuals(fit, type = "coxsnell")
  expect_equal(cs, -patropos(d$time, pr$alpha, pr$phi, pr$omega,
                             lower.tail = FALSE, log.p = TRUE))
  set.seed(1)
  qr <- residuals(fit)
  obs <- d$status == 1
  expect_equal(qr[obs], stats::qnorm(patropos(d$time[obs], pr$alpha,
                                              pr$phi[obs], pr$omega[obs])))
  lower <- stats::qnorm(patropos(d$time[!obs], pr$alpha, pr$phi[!obs],
                                 pr$omega[!obs]))
  expect_true(all(qr[!obs] >= lower))
  expect_output(print(fit), "censored")
  expect_output(print(summary(fit)), "censored")
  # under the model the uncensored quantile residuals look normal
  fit0 <- atropos_reg(y ~ z, data = d)
  expect_gt(stats::shapiro.test(residuals(fit0))$p.value, 0.001)
})

test_that("simulate draws from the fitted model reproducibly", {
  d <- sim_reg(200, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 209)
  fit <- atropos_reg(y ~ z, data = d)
  s1 <- simulate(fit, nsim = 3, seed = 10)
  s2 <- simulate(fit, nsim = 3, seed = 10)
  expect_equal(dim(s1), c(200L, 3L))
  expect_identical(s1, s2)
  expect_equal(attr(s1, "seed"), 10, ignore_attr = TRUE)
  set.seed(5)
  s3 <- simulate(fit)
  expect_named(s3, "sim_1")
  big <- simulate(fit, nsim = 400, seed = 1)
  expect_equal(rowMeans(big)[1:5], fitted(fit)[1:5], tolerance = 0.25,
               ignore_attr = TRUE)
})

test_that("the methods and the printed summary work", {
  d <- sim_reg(300, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 210)
  fit <- atropos_reg(y ~ z, data = d)
  expect_equal(dim(vcov(fit)), c(4L, 4L))
  expect_equal(attr(logLik(fit), "df"), fit$df)
  expect_equal(AIC(fit), 2 * fit$df - 2 * fit$loglik)
  expect_output(print(fit), "Atropos mean regression")
  s <- summary(fit)
  expect_s3_class(s, "summary.atropos_reg")
  expect_equal(colnames(s$coefficients),
               c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
  expect_output(print(s), "Models compared")
  cens <- atropos_reg(y ~ z, data = d, boundaries = FALSE)
  expect_equal(nrow(cens$models), 1L)
  expect_output(print(summary(cens)), "Shape")
  fr <- atropos_reg(y ~ z, data = d, fixed = list(alpha = 0))
  expect_equal(fr$model, "frullani")
  expect_true(is.na(summary(fr)$shape["alpha", "Std. Error"]))
})

test_that("other links work", {
  d <- sim_reg(300, c(0.2, 0.3), alpha = 0.4, psi = 4, seed = 211)
  fit <- atropos_reg(y ~ z, data = d, link = "identity")
  expect_equal(fit$link, "identity")
  expect_equal(predict(fit, type = "link"), fitted(fit))
  expect_true(all(fitted(fit) > 0))
  fit_s <- atropos_reg(y ~ z, data = d, link = "sqrt")
  expect_equal(fitted(fit_s), predict(fit_s, type = "link")^2)
})

test_that("bad input is rejected", {
  d <- sim_reg(50, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 212)
  expect_error(atropos_reg(I(y - 10) ~ z, data = d), "positive")
  expect_error(atropos_reg(cbind(y, y) ~ z, data = d), "numeric vector")
  expect_error(atropos_reg(y ~ 0, data = d), "at least one")
  expect_error(atropos_reg(y ~ z, data = d, link = "logit"), "link")
  expect_error(atropos_reg(y ~ z, data = d, fixed = list(phi = 1)), "named")
  expect_error(atropos_reg(y ~ z, data = d, fixed = list(alpha = 1)), "alpha")
  expect_error(atropos_reg(y ~ z, data = d, fixed = list(psi = -1)), "psi")
  expect_error(atropos_reg(y ~ z, data = d, fixed = list(psi = c(1, 2))),
               "single")
  skip_if_not_installed("survival")
  d$s <- c(1, rep(0, 49))
  expect_error(atropos_reg(survival::Surv(y, s) ~ z, data = d), "two uncensored")
  expect_error(atropos_reg(survival::Surv(y, y + 1, s) ~ z, data = d),
               "not supported")
})

test_that("a link-scale start with negative means falls back to a constant", {
  z <- c(seq(0, 0.5, length.out = 20), 1)
  y <- c(rep(0.01, 20), 50)
  b <- reg_start(y, cbind(`(Intercept)` = 1, z = z), reg_link("identity"))
  expect_equal(b, c(mean(y), 0), ignore_attr = TRUE)
  fit <- atropos_reg(y ~ z, link = "identity")
  expect_true(all(fitted(fit) > 0))
})

test_that("interval-censored responses give the censored likelihood", {
  skip_if_not_installed("survival")
  d <- sim_reg(400, c(0.2, 0.5), alpha = 0.4, psi = 4, seed = 213)
  d$lo <- floor(d$y * 2) / 2
  d$hi <- d$lo + 0.5
  fit <- atropos_reg(survival::Surv(lo, hi, type = "interval2") ~ z, data = d)
  expect_equal(fit$events, 0L)
  pr <- reg_par(fit, fitted(fit))
  ll <- sum(log(patropos(d$hi, pr$alpha, pr$phi, pr$omega) -
                  patropos(d$lo, pr$alpha, pr$phi, pr$omega)))
  expect_equal(fit$loglik, ll, tolerance = 1e-8)
  # close to the fit on the exact values
  exact <- atropos_reg(y ~ z, data = d)
  expect_equal(coef(fit), coef(exact), tolerance = 0.1)
  expect_output(print(fit), "400 interval-censored")
  expect_error(residuals(fit, type = "coxsnell"), "exact or right")
  set.seed(1)
  r <- residuals(fit)
  a <- stats::qnorm(patropos(d$lo, pr$alpha, pr$phi, pr$omega))
  b <- stats::qnorm(patropos(d$hi, pr$alpha, pr$phi, pr$omega))
  expect_true(all(r >= a & r <= b))
})

test_that("the likelihood is infinite where the mean makes the rates overflow", {
  # with the identity link a positive mean of 1e-320 gives
  # phi = E(X; alpha, 1, psi) / mu = Inf, an invalid point
  cens <- cens_from_x(c(1, 2), NULL)
  X <- matrix(1, 2, 1)
  lk <- stats::make.link("identity")
  expect_identical(reg_nll(1e-320, 0.5, 1, cens, X, lk), Inf)
  expect_true(is.finite(reg_nll(1, 0.5, 1, cens, X, lk)))
})
