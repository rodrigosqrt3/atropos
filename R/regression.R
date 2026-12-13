#' Atropos mean regression
#'
#' Fits an Atropos regression model in which the mean of the response
#' depends on covariates through a link function, while the shape parameters
#' `alpha` and \eqn{\psi = \omega / \phi} are common to all observations. The
#' response may be censored (right, left or interval censoring), given as a
#' [survival::Surv()] object.
#'
#' @details
#' Since `phi` is a rate, the mean of the Atropos distribution is
#' \eqn{E(X) = m(\alpha, \psi) / \phi} with
#' \deqn{m(\alpha, \psi) = \frac{\alpha\{1 - (1 + \psi)^{\alpha - 1}\}}{(1 +
#'   \psi)^\alpha - 1},}
#' the mean when `phi = 1` (see [atropos_mean()]). With
#' \eqn{g(\mu_i) = x_i^\top \beta}, the rates of observation \eqn{i} are
#' \eqn{\phi_i = m(\alpha, \psi) / \mu_i} and \eqn{\omega_i = \psi \phi_i}, so
#' all observations share the standardised shape and the covariates rescale
#' the distribution. The mean is the quantity modelled, and the quantiles
#' are proportional to it.
#'
#' The likelihood is maximised over \eqn{\beta}, \eqn{\mathrm{logit}(\alpha)}
#' and \eqn{\log \psi}. As in [atropos_fit()], the boundary models are fitted
#' too: Gamma regression (\eqn{\psi = 0}, shape \eqn{1 - \alpha \le 1}),
#' Frullani exponential regression (\eqn{\alpha = 0}) and exponential
#' regression, and the model with the largest likelihood is returned. Near the
#' Gamma boundary \eqn{\psi} is weakly identified: its standard error can be
#' huge or missing, while the regression coefficients stay well estimated.
#'
#' @param formula a model formula. The response is a positive numeric vector
#'   or a [survival::Surv()] object of type `"right"`, `"left"`, `"interval"`
#'   or `"interval2"` (see [atropos_fit()] for the likelihood).
#' @param data an optional data frame with the variables in `formula`.
#' @param subset an optional vector selecting the observations to use.
#' @param na.action a function for missing values, as in [stats::lm()].
#' @param link the link function for the mean: `"log"` (default),
#'   `"identity"`, `"sqrt"` or `"inverse"`.
#' @param fixed optional named list holding `alpha` and/or `psi` fixed.
#' @param boundaries logical; if `TRUE` (default) the boundary models are
#'   fitted too, unless `fixed` already fixes `alpha` or `psi`.
#' @param control list passed to [stats::optim()].
#'
#' @return An object of class `"atropos_reg"`, a list with elements
#'   \describe{
#'     \item{`coefficients`}{regression coefficients \eqn{\beta};}
#'     \item{`shape`}{`alpha` and `psi`;}
#'     \item{`vcov`}{covariance matrix of the free parameters among
#'       \eqn{\beta}, `alpha` and `psi`;}
#'     \item{`loglik`, `df`, `model`, `models`, `convergence`}{as in
#'       [atropos_fit()];}
#'     \item{`fitted.values`, `linear.predictors`}{the means \eqn{\mu_i} and
#'       \eqn{x_i^\top \beta};}
#'     \item{`data`, `n`, `events`}{the response as in [atropos_fit()], the
#'       number of observations and of exact values;}
#'     \item{`link`, `terms`, `xlevels`, `contrasts`, `call`}{model
#'       information.}
#'   }
#'   Methods exist for [print()], [summary()], [coef()], [vcov()],
#'   [logLik()], [nobs()], [fitted()], [predict()], [residuals()] and
#'   [simulate()].
#'
#' @seealso [atropos_fit()] for a model without covariates,
#'   [predict.atropos_reg()], [residuals.atropos_reg()].
#'
#' @examples
#' set.seed(2)
#' z <- runif(300, -1, 1)
#' mu <- exp(0.2 + 0.5 * z)
#' m <- atropos_mean(0.4, 1, 4)   # mean when phi = 1
#' y <- ratropos(300, alpha = 0.4, phi = m / mu, omega = 4 * m / mu)
#' fit <- atropos_reg(y ~ z)
#' summary(fit)
#'
#' # censored at 3, with a Surv() response
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   d <- data.frame(time = pmin(y, 3), status = as.numeric(y <= 3), z = z)
#'   atropos_reg(survival::Surv(time, status) ~ z, data = d)
#' }
#' @export
atropos_reg <- function(formula, data, subset, na.action, link = "log",
                        fixed = NULL, boundaries = TRUE, control = list()) {
  call <- match.call()
  mf <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data", "subset", "na.action"), names(mf), 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  mt <- attr(mf, "terms")
  cens <- reg_response(stats::model.response(mf))
  X <- stats::model.matrix(mt, mf)
  if (ncol(X) == 0L) {
    stop("the model needs at least one regression coefficient", call. = FALSE)
  }
  lk <- reg_link(link)
  fixed <- check_reg_fixed(fixed)
  if (sum(cens$code != 0L) < 2) {
    stop("at least two uncensored observations are needed", call. = FALSE)
  }

  fits <- list(atropos = reg_one(cens, X, lk, fixed, control))
  if (boundaries && is.null(fixed$alpha) && is.null(fixed$psi)) {
    fits$gamma <- reg_one(cens, X, lk, list(psi = 0), control)
    fits$frullani <- reg_one(cens, X, lk, list(alpha = 0), control)
    fits$exponential <- reg_one(cens, X, lk, list(alpha = 0, psi = 0),
                                control)
  }
  ll <- vapply(fits, `[[`, numeric(1), "loglik")
  df <- vapply(fits, `[[`, numeric(1), "df")
  models <- data.frame(model = names(fits), loglik = unname(ll),
                       df = unname(df), AIC = unname(2 * df - 2 * ll))
  best <- names(fits)[which.max(ll + 1e-6 * (max(df) - df))]
  out <- fits[[best]]
  a0 <- out$shape[["alpha"]] == 0
  p0 <- out$shape[["psi"]] == 0
  out$model <- if (a0 && p0) "exponential" else if (p0) "gamma"
               else if (a0) "frullani" else "atropos"
  out$models <- models
  out$data <- cens
  out$n <- nrow(cens)
  out$events <- sum(cens$code == 1L)
  out$link <- lk$name
  out$terms <- mt
  out$xlevels <- stats::.getXlevels(mt, mf)
  out$contrasts <- attr(X, "contrasts")
  out$na.action <- attr(mf, "na.action")
  out$call <- call
  class(out) <- "atropos_reg"
  out
}

reg_response <- function(y) {
  if (inherits(y, "Surv")) {
    return(cens_from_surv(y))
  }
  if (!is.numeric(y) || !is.null(dim(y))) {
    stop("the response must be a numeric vector or a Surv() object",
         call. = FALSE)
  }
  if (any(!is.finite(y)) || any(y <= 0)) {
    stop("the response must be positive and finite; for data with zeros, ",
         "consider a two-part model", call. = FALSE)
  }
  cens_new(y, NA_real_, 1L)
}

reg_link <- function(link) {
  if (!is.character(link) || length(link) != 1L ||
      !link %in% c("log", "identity", "sqrt", "inverse")) {
    stop("'link' must be one of \"log\", \"identity\", \"sqrt\", \"inverse\"",
         call. = FALSE)
  }
  lk <- stats::make.link(link)
  lk$name <- link
  lk
}

check_reg_fixed <- function(fixed) {
  if (is.null(fixed)) {
    return(list())
  }
  fixed <- as.list(fixed)
  if (is.null(names(fixed)) || !all(names(fixed) %in% c("alpha", "psi")) ||
      anyDuplicated(names(fixed))) {
    stop("'fixed' must be a named list with names among alpha, psi",
         call. = FALSE)
  }
  ok <- vapply(fixed, function(v) is.numeric(v) && length(v) == 1L &&
                 is.finite(v), logical(1))
  if (!all(ok)) {
    stop("each value in 'fixed' must be a single finite number", call. = FALSE)
  }
  if (!is.null(fixed$alpha) && (fixed$alpha < 0 || fixed$alpha >= 1)) {
    stop("'alpha' must be in [0, 1)", call. = FALSE)
  }
  if (!is.null(fixed$psi) && fixed$psi < 0) {
    stop("'psi' must be non-negative", call. = FALSE)
  }
  fixed
}

# Shape on the natural scale from the unconstrained one.
reg_shape <- function(theta, fixed) {
  a <- if (is.null(fixed$alpha)) stats::plogis(theta[["alpha"]]) else fixed$alpha
  s <- if (is.null(fixed$psi)) exp(theta[["psi"]]) else fixed$psi
  c(alpha = a, psi = s)
}

# Negative log-likelihood at (beta, alpha, psi) on the natural scale.
reg_nll <- function(beta, alpha, psi, cens, X, lk) {
  if (!is.finite(alpha) || alpha < 0 || alpha >= 1 || !is.finite(psi) ||
      psi < 0) {
    return(Inf)
  }
  eta <- drop(X %*% beta)
  mu <- lk$linkinv(eta)
  if (any(!is.finite(mu)) || any(mu <= 0)) {
    return(Inf)
  }
  phi <- atropos_mean(alpha, 1, psi) / mu
  if (!all(valid_par(alpha, phi, psi * phi))) {
    return(Inf)
  }
  atropos_nll(alpha, phi, psi * phi, cens)
}

reg_one <- function(cens, X, lk, fixed, control) {
  p <- ncol(X)
  free_shape <- setdiff(c("alpha", "psi"), names(fixed))
  nll <- function(th) {
    beta <- th[seq_len(p)]
    sh <- reg_shape(th[-seq_len(p)], fixed)
    # the optimiser may visit extreme values, where numerical warnings are
    # expected and the value is replaced anyway
    v <- suppressWarnings(reg_nll(beta, sh[["alpha"]], sh[["psi"]], cens,
                                  X, lk))
    if (is.finite(v)) v else 1e300
  }

  # Start: least squares on the link scale, the intercept shifted to match
  # the mean of the response.
  b0 <- reg_start(cens_center(cens), X, lk)
  a_grid <- if (is.null(fixed$alpha)) c(0.2, 0.5, 0.8) else fixed$alpha
  s_grid <- if (is.null(fixed$psi)) c(0.5, 5, 50) else fixed$psi
  g <- expand.grid(alpha = a_grid, psi = s_grid)
  starts <- lapply(seq_len(nrow(g)), function(i) {
    th <- c(alpha = stats::qlogis(g$alpha[i]), psi = log(g$psi[i]))
    c(b0, th[free_shape])
  })
  vals <- vapply(starts, nll, numeric(1))
  best <- NULL
  for (i in order(vals)[seq_len(min(2L, length(vals)))]) {
    o <- stats::optim(starts[[i]], nll, method = "BFGS",
                      control = c(control, list(maxit = 500)))
    if (length(starts[[i]]) %in% 2:6) {
      o2 <- stats::optim(o$par, nll, control = c(control, list(maxit = 2000)))
      o <- stats::optim(o2$par, nll, method = "BFGS", control = control)
    }
    if (is.null(best) || o$value < best$value) best <- o
  }
  th <- best$par
  beta <- th[seq_len(p)]
  names(beta) <- colnames(X)
  sh <- reg_shape(th[-seq_len(p)], fixed)

  # Covariance on the natural scale of the free parameters.
  nat <- c(beta, sh[free_shape])
  nll_nat <- function(v) {
    b <- v[seq_len(p)]
    s <- sh
    s[free_shape] <- v[-seq_len(p)]
    r <- suppressWarnings(reg_nll(b, s[["alpha"]], s[["psi"]], cens, X, lk))
    if (is.finite(r)) r else 1e300
  }
  vc <- tryCatch({
    h <- stats::optimHess(nat, nll_nat)
    v <- solve(h)
    if (any(!is.finite(v)) || any(diag(v) <= 0)) stop("not positive")
    v
  }, error = function(e) {
    matrix(NA_real_, length(nat), length(nat))
  })
  dimnames(vc) <- list(names(nat), names(nat))

  eta <- drop(X %*% beta)
  list(coefficients = beta, shape = sh, vcov = vc, loglik = -best$value,
       df = p + length(free_shape), convergence = best$convergence,
       fitted.values = lk$linkinv(eta), linear.predictors = eta)
}

reg_start <- function(y, X, lk) {
  b <- tryCatch(stats::lm.fit(X, lk$linkfun(y))$coefficients,
                error = function(e) rep(NA_real_, ncol(X)))
  b[is.na(b)] <- 0
  int <- which(colnames(X) == "(Intercept)")
  if (lk$name == "log" && length(int)) {
    b[int] <- b[int] + log(mean(y / exp(drop(X %*% b))))
  }
  mu <- lk$linkinv(drop(X %*% b))
  if (any(!is.finite(mu)) || any(mu <= 0)) {
    # fall back to a constant mean
    b <- rep(0, ncol(X))
    if (length(int)) b[int] <- lk$linkfun(mean(y))
  }
  b
}

#' @export
print.atropos_reg <- function(x, digits = max(3L, getOption("digits") - 3L),
                              ...) {
  cat("Atropos mean regression (", x$link, " link)\n", sep = "")
  cat("Model:", x$model, "\n\nCoefficients:\n")
  print(x$coefficients, digits = digits)
  cat("\nShape:\n")
  print(x$shape, digits = digits)
  cat("\nLog-likelihood: ", format(x$loglik, digits = digits + 3L),
      " (df = ", x$df, "), n = ", x$n, cens_describe(x$data), "\n", sep = "")
  invisible(x)
}

#' Summarise an Atropos regression
#'
#' @param object a fit from [atropos_reg()].
#' @param x a `summary.atropos_reg` object.
#' @param digits number of significant digits to print.
#' @param ... unused.
#'
#' @return `summary()` returns an object of class `"summary.atropos_reg"`
#'   with a coefficient table (estimate, standard error, z value and Wald
#'   p-value), the shape parameters with their standard errors, and the
#'   comparison of the models fitted. Wald inference for a shape parameter at
#'   a boundary, or with a singular information matrix, is not given.
#' @export
summary.atropos_reg <- function(object, ...) {
  se <- rep(NA_real_, length(object$coefficients))
  names(se) <- names(object$coefficients)
  dv <- diag(object$vcov)
  common <- intersect(names(se), names(dv))
  se[common] <- sqrt(dv[common])
  z <- object$coefficients / se
  tab <- cbind(Estimate = object$coefficients, `Std. Error` = se,
               `z value` = z, `Pr(>|z|)` = 2 * stats::pnorm(-abs(z)))
  sse <- c(alpha = NA_real_, psi = NA_real_)
  for (nm in intersect(names(sse), names(dv))) sse[[nm]] <- sqrt(dv[[nm]])
  shape <- cbind(Estimate = object$shape, `Std. Error` = sse)
  out <- list(call = object$call, link = object$link, model = object$model,
              coefficients = tab, shape = shape, loglik = object$loglik,
              df = object$df, n = object$n, events = object$events,
              data = object$data,
              models = object$models)
  class(out) <- "summary.atropos_reg"
  out
}

#' @rdname summary.atropos_reg
#' @export
print.summary.atropos_reg <- function(x, digits = max(3L, getOption("digits") - 3L),
                                      ...) {
  cat("Call:\n")
  print(x$call)
  cat("\nAtropos mean regression (", x$link, " link), model: ", x$model,
      "\n\nCoefficients:\n", sep = "")
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "NA")
  cat("\nShape:\n")
  print(x$shape, digits = digits, na.print = "")
  cat("\nLog-likelihood: ", format(x$loglik, digits = digits + 3L),
      " (df = ", x$df, "), n = ", x$n, cens_describe(x$data), "\n", sep = "")
  if (nrow(x$models) > 1L) {
    cat("\nModels compared:\n")
    m <- x$models
    rownames(m) <- m$model
    print(m[, c("loglik", "df", "AIC")], digits = digits + 3L)
  }
  invisible(x)
}

#' @export
coef.atropos_reg <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.atropos_reg <- function(object, ...) {
  object$vcov
}

#' @export
logLik.atropos_reg <- function(object, ...) {
  structure(object$loglik, df = object$df, nobs = object$n, class = "logLik")
}

#' @export
nobs.atropos_reg <- function(object, ...) {
  object$n
}

#' @importFrom stats fitted
#' @export
fitted.atropos_reg <- function(object, ...) {
  object$fitted.values
}

# Per-observation parameters for given means.
reg_par <- function(object, mu) {
  a <- object$shape[["alpha"]]
  s <- object$shape[["psi"]]
  phi <- atropos_mean(a, 1, s) / mu
  list(alpha = a, phi = phi, omega = s * phi)
}

reg_newx <- function(object, newdata) {
  if (missing(newdata) || is.null(newdata)) {
    return(NULL)
  }
  tt <- stats::delete.response(object$terms)
  mf <- stats::model.frame(tt, newdata, xlev = object$xlevels,
                           na.action = stats::na.pass)
  stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
}

#' Predictions from an Atropos regression
#'
#' @param object a fit from [atropos_reg()].
#' @param newdata optional data frame of covariates; by default the data
#'   used in the fit.
#' @param type `"response"` for the mean, `"link"` for the linear predictor,
#'   `"quantile"` for the quantiles of order `p`, `"survival"` for
#'   \eqn{P(X > t)} at `times`, or `"density"` for the density at `times`.
#' @param p probabilities for `type = "quantile"`.
#' @param times times for `type = "survival"` and `type = "density"`.
#' @param ... unused.
#'
#' @return A vector for `"response"` and `"link"`, and for the other types a
#'   vector when `p` or `times` has length 1 and otherwise a matrix with one
#'   row per observation and one column per value of `p` or `times`.
#'
#' @examples
#' set.seed(3)
#' z <- runif(200)
#' y <- ratropos(200, 0.4, phi = 2 * exp(-z), omega = 8 * exp(-z))
#' fit <- atropos_reg(y ~ z)
#' nd <- data.frame(z = c(0, 0.5, 1))
#' predict(fit, nd)
#' predict(fit, nd, type = "quantile", p = c(0.1, 0.5, 0.9))
#' predict(fit, nd, type = "survival", times = 1)
#' @importFrom stats predict
#' @export
predict.atropos_reg <- function(object, newdata, type = c("response", "link",
                                "quantile", "survival", "density"),
                                p = 0.5, times = NULL, ...) {
  type <- match.arg(type)
  X <- reg_newx(object, if (missing(newdata)) NULL else newdata)
  eta <- if (is.null(X)) object$linear.predictors
         else drop(X %*% object$coefficients)
  if (type == "link") {
    return(eta)
  }
  mu <- reg_linkinv(object)(eta)
  if (type == "response") {
    return(mu)
  }
  pr <- reg_par(object, mu)
  v <- if (type == "quantile") p else times
  if (is.null(v) || !is.numeric(v)) {
    stop("'", if (type == "quantile") "p" else "times",
         "' must be numeric for type = \"", type, "\"", call. = FALSE)
  }
  out <- vapply(v, function(vj) {
    switch(type,
      quantile = qatropos(vj, pr$alpha, pr$phi, pr$omega),
      survival = patropos(vj, pr$alpha, pr$phi, pr$omega, lower.tail = FALSE),
      density = datropos(vj, pr$alpha, pr$phi, pr$omega)
    )
  }, numeric(length(mu)))
  if (length(v) == 1L) drop(out) else {
    out <- matrix(out, nrow = length(mu))
    colnames(out) <- format(v)
    out
  }
}

reg_linkinv <- function(object) {
  stats::make.link(object$link)$linkinv
}

#' Residuals of an Atropos regression
#'
#' @param object a fit from [atropos_reg()].
#' @param type `"quantile"` (default) for randomised quantile residuals, or
#'   `"coxsnell"` for Cox-Snell residuals.
#' @param ... unused.
#'
#' @details
#' Cox-Snell residuals are \eqn{r_i = -\log \hat S(y_i)}; if the model holds
#' they behave like a right-censored sample from the standard exponential
#' distribution. They are defined for exact and right-censored values only.
#'
#' Quantile residuals (Dunn and Smyth, 1996) are
#' \eqn{\Phi^{-1}(\hat F(y_i))} for exact values. For a censored value,
#' known to lie in an interval \eqn{(l_i, u_i]} (with \eqn{u_i = \infty}
#' for right censoring and \eqn{l_i = 0} for left censoring), the residual
#' is \eqn{\Phi^{-1}(U_i)} with \eqn{U_i} uniform on
#' \eqn{(\hat F(l_i), \hat F(u_i)]}. This is the randomisation Dunn and
#' Smyth (1996, Section 3) use for discrete responses, applied to the
#' probability interval of the censored value. The residuals are then random
#' (set a seed for reproducibility). If the model holds they are close to a
#' standard normal sample.
#'
#' @return A numeric vector, one residual per observation.
#'
#' @references
#' Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
#' *Journal of Computational and Graphical Statistics*, 5(3), 236--244.
#' \doi{10.1080/10618600.1996.10474708}
#' @importFrom stats residuals
#' @export
residuals.atropos_reg <- function(object, type = c("quantile", "coxsnell"),
                                  ...) {
  type <- match.arg(type)
  pr <- reg_par(object, object$fitted.values)
  d <- object$data
  if (type == "coxsnell") {
    if (any(d$code %in% c(2L, 3L))) {
      stop("Cox-Snell residuals need exact or right-censored values",
           call. = FALSE)
    }
    return(-patropos(d$time1, pr$alpha, pr$phi, pr$omega, lower.tail = FALSE,
                     log.p = TRUE))
  }
  lo <- ifelse(d$code == 2L, 0, d$time1)
  hi <- ifelse(d$code == 0L, Inf, ifelse(d$code == 3L, d$time2, d$time1))
  u <- patropos(d$time1, pr$alpha, pr$phi, pr$omega)
  cens <- d$code != 1L
  if (any(cens)) {
    a <- patropos(lo[cens], pr$alpha, pr$phi[cens], pr$omega[cens])
    b <- patropos(hi[cens], pr$alpha, pr$phi[cens], pr$omega[cens])
    u[cens] <- stats::runif(sum(cens), a, b)
  }
  stats::qnorm(u)
}

#' Simulate responses from an Atropos regression
#'
#' @param object a fit from [atropos_reg()].
#' @param nsim number of response vectors to simulate.
#' @param seed optional seed, as in [stats::simulate()].
#' @param ... unused.
#'
#' @return A data frame with `nsim` columns, each a simulated response
#'   vector (uncensored) at the fitted means, with the seed as attribute
#'   `"seed"`, as for [stats::simulate()].
#' @importFrom stats simulate
#' @export
simulate.atropos_reg <- function(object, nsim = 1, seed = NULL, ...) {
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1) # nocov
  }
  if (is.null(seed)) {
    rng <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    rng <- structure(seed, kind = as.list(RNGkind()))
  }
  pr <- reg_par(object, object$fitted.values)
  n <- length(object$fitted.values)
  sims <- replicate(nsim, ratropos(n, pr$alpha, pr$phi, pr$omega),
                    simplify = FALSE)
  out <- as.data.frame(sims)
  names(out) <- paste0("sim_", seq_len(nsim))
  attr(out, "seed") <- rng
  out
}
