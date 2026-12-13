#' Maximum likelihood fit of the Atropos distribution
#'
#' Fits the Atropos distribution to positive data, possibly censored (right,
#' left or interval censoring), by maximum likelihood. The two boundary models of the family, the Gamma
#' distribution (`omega = 0`) and the Frullani exponential distribution
#' (`alpha = 0`), and their common corner, the exponential distribution, are
#' fitted as well, and the fit with the largest likelihood is returned.
#'
#' @details
#' The log-likelihood adds \eqn{\log f(x_i)} for an exact value,
#' \eqn{\log S(x_i)} for a right-censored one, \eqn{\log F(x_i)} for a
#' left-censored one and \eqn{\log\{F(u_i) - F(l_i)\}} for a value known
#' only to lie in \eqn{(l_i, u_i]}, where \eqn{F} is the distribution
#' function and \eqn{S = 1 - F}. Censored data are given as a
#' [survival::Surv()] object; interval censoring with \eqn{l_i = 0} is
#' allowed, for values known only to be below \eqn{u_i}. It is
#' maximised with [stats::optim()] over \eqn{\mathrm{logit}(\alpha)},
#' \eqn{\log \phi} and \eqn{\log \omega}, starting from a grid of values of
#' \eqn{\alpha} and \eqn{\omega / \phi} with `phi` chosen to match the
#' sample mean.
#'
#' When the data favour a boundary, the free three-parameter fit drifts
#' towards it and its likelihood approaches the boundary fit from below; the
#' boundary fit is then returned, with the boundary parameter fixed. Baker
#' (2014, Table 1) found this for weaning times, where the Frullani
#' exponential fits better than the Gamma distribution. At a boundary the
#' usual asymptotic theory does not hold for the boundary parameter, so its
#' standard error is not given; the other standard errors are those of the
#' boundary model. Comparisons between the models are in the `models`
#' element of the result.
#'
#' Parameters given in `fixed` are held at their values. `fixed = list(alpha
#' = 0)` fits the Frullani exponential distribution, `fixed = list(omega =
#' 0)` the Gamma distribution with shape at most 1.
#'
#' @param x positive numeric vector of observations (times), or a
#'   [survival::Surv()] object of type `"right"`, `"left"`, `"interval"` or
#'   `"interval2"`.
#' @param status optional vector of event indicators for a numeric `x`, 1
#'   for an observed value and 0 for a right-censored one; by default all
#'   values are observed.
#' @param fixed optional named list of parameter values to hold fixed, with
#'   names among `alpha`, `phi` and `omega`.
#' @param boundaries logical; if `TRUE` (default) the boundary models are
#'   fitted too, unless `fixed` already fixes `alpha` or `omega`, or fixes
#'   `phi` at 0 (the boundaries need `phi > 0`).
#' @param control list passed to [stats::optim()].
#'
#' @return An object of class `"atropos_fit"`, a list with elements
#'   \describe{
#'     \item{`estimate`}{named vector of `alpha`, `phi` and `omega`;}
#'     \item{`se`}{standard errors (`NA` for fixed or boundary parameters);}
#'     \item{`vcov`}{covariance matrix of the free parameters;}
#'     \item{`loglik`}{maximised log-likelihood;}
#'     \item{`df`}{number of free parameters;}
#'     \item{`model`}{`"atropos"`, `"gamma"`, `"frullani"` or
#'       `"exponential"`;}
#'     \item{`models`}{data frame with the log-likelihood, number of free
#'       parameters and AIC of each model fitted;}
#'     \item{`n`, `events`}{number of observations and of exact values;}
#'     \item{`convergence`}{the [stats::optim()] code of the returned fit;}
#'     \item{`data`}{the data as a data frame with columns `time1`, `time2`
#'       and `code` (1 exact, 0 right, 2 left, 3 interval censored, as in
#'       [survival::Surv()]);}
#'     \item{`call`}{the call.}
#'   }
#'   Methods exist for [coef()], [vcov()], [logLik()], [nobs()] and
#'   [print()], so [AIC()] and [BIC()] work.
#'
#' @references
#' Baker, R. (2014). Properties and applications of some distributions
#' derived from Frullani's integral. arXiv:1408.3490.
#' \doi{10.48550/arXiv.1408.3490}
#'
#' @seealso [Atropos] for the distribution.
#'
#' @examples
#' set.seed(1)
#' x <- ratropos(300, alpha = 0.5, phi = 1, omega = 9)
#' fit <- atropos_fit(x)
#' fit
#' AIC(fit)
#'
#' # right-censored data: censor at 2
#' status <- as.numeric(x <= 2)
#' atropos_fit(pmin(x, 2), status)
#'
#' # the Frullani exponential distribution only
#' atropos_fit(x, fixed = list(alpha = 0))
#'
#' # interval-censored data: values known only up to the unit interval
#' \donttest{
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   y <- survival::Surv(floor(x), floor(x) + 1, type = "interval2")
#'   atropos_fit(y)
#' }
#' }
#' @export
atropos_fit <- function(x, status = NULL, fixed = NULL, boundaries = TRUE,
                        control = list()) {
  call <- match.call()
  if (inherits(x, "Surv")) {
    if (!is.null(status)) {
      stop("give 'status' only with a numeric 'x'", call. = FALSE)
    }
    cens <- cens_from_surv(x)
  } else {
    cens <- cens_from_x(x, status)
  }
  if (sum(cens$code != 0L) < 2) {
    stop("at least two uncensored observations are needed", call. = FALSE)
  }
  fixed <- check_fixed(fixed)

  fits <- list(atropos = fit_one(cens, fixed, control))
  # The boundaries need phi > 0, so they are skipped when phi is fixed at 0.
  phi_ok <- is.null(fixed$phi) || fixed$phi > 0
  if (boundaries && phi_ok && is.null(fixed$alpha) && is.null(fixed$omega)) {
    fits$gamma <- fit_one(cens, c(fixed, list(omega = 0)), control)
    fits$frullani <- fit_one(cens, c(fixed, list(alpha = 0)), control)
    if (is.null(fixed$phi)) {
      fits$exponential <- fit_one(cens, c(fixed, list(alpha = 0, omega = 0)),
                                  control)
    }
  }
  ll <- vapply(fits, `[[`, numeric(1), "loglik")
  df <- vapply(fits, `[[`, numeric(1), "df")
  models <- data.frame(model = names(fits), loglik = unname(ll),
                       df = unname(df), AIC = unname(2 * df - 2 * ll))

  # A boundary model wins ties: the interior fit can only approach it.
  best <- names(fits)[which.max(ll + 1e-6 * (3 - df))]
  out <- fits[[best]]
  out$model <- model_name(out$estimate, fixed)
  out$models <- models
  out$n <- nrow(cens)
  out$events <- sum(cens$code == 1L)
  out$data <- cens
  out$call <- call
  class(out) <- "atropos_fit"
  out
}

check_fixed <- function(fixed) {
  if (is.null(fixed)) {
    return(list())
  }
  fixed <- as.list(fixed)
  if (is.null(names(fixed)) ||
      !all(names(fixed) %in% c("alpha", "phi", "omega")) ||
      anyDuplicated(names(fixed))) {
    stop("'fixed' must be a named list with names among alpha, phi, omega",
         call. = FALSE)
  }
  bad <- vapply(fixed, function(v) !is.numeric(v) || length(v) != 1L ||
                  !is.finite(v), logical(1))
  if (any(bad)) {
    stop("each value in 'fixed' must be a single finite number", call. = FALSE)
  }
  if (length(fixed) == 3L) {
    stop("at least one parameter must be free", call. = FALSE)
  }
  probe <- c(alpha = 0.5, phi = 1, omega = 1)
  probe[names(fixed)] <- unlist(fixed)
  if (!valid_par(probe[["alpha"]], probe[["phi"]], probe[["omega"]])) {
    stop("the values in 'fixed' are outside the parameter space", call. = FALSE)
  }
  fixed
}

model_name <- function(est, fixed) {
  a0 <- est[["alpha"]] == 0
  w0 <- est[["omega"]] == 0
  if (a0 && w0) "exponential" else if (w0) "gamma" else if (a0) "frullani"
  else "atropos"
}

# Negative log-likelihood at natural parameters (scalars, or one per
# observation in a regression).
atropos_nll <- function(alpha, phi, omega, cens) {
  if (!all(valid_par(alpha, phi, omega))) {
    return(Inf)
  }
  ll <- sum(cens_loglik(alpha, phi, omega, cens))
  if (is.na(ll)) Inf else -ll # nocov
}

# Free parameters live on an unconstrained scale: logit(alpha), log(phi),
# log(omega).
to_natural <- function(theta, free, fixed) {
  p <- c(alpha = NA_real_, phi = NA_real_, omega = NA_real_)
  p[names(fixed)] <- unlist(fixed)
  if ("alpha" %in% free) p[["alpha"]] <- stats::plogis(theta[["alpha"]])
  if ("phi" %in% free) p[["phi"]] <- exp(theta[["phi"]])
  if ("omega" %in% free) p[["omega"]] <- exp(theta[["omega"]])
  p
}

fit_one <- function(cens, fixed, control) {
  free <- setdiff(c("alpha", "phi", "omega"), names(fixed))
  nll <- function(theta) {
    names(theta) <- free
    p <- to_natural(theta, free, fixed)
    # the optimiser may visit extreme values, where numerical warnings are
    # expected and the value is replaced anyway
    v <- suppressWarnings(atropos_nll(p[["alpha"]], p[["phi"]], p[["omega"]],
                                      cens))
    if (is.finite(v)) v else 1e300
  }

  # Exponential corner with phi free and only right censoring: closed form.
  if (identical(free, "phi") && fixed$alpha == 0 && fixed$omega == 0 &&
      all(cens$code %in% c(0L, 1L))) {
    d <- sum(cens$code == 1L)
    phi <- d / sum(cens$time1)
    est <- c(alpha = 0, phi = phi, omega = 0)
    se <- c(alpha = NA, phi = phi / sqrt(d), omega = NA)
    return(list(estimate = est, se = se,
                vcov = matrix(se[["phi"]]^2, 1, 1,
                              dimnames = list("phi", "phi")),
                loglik = -atropos_nll(0, phi, 0, cens), df = 1,
                convergence = 0L))
  }

  starts <- start_grid(cens_center(cens), fixed, free)
  vals <- apply(starts, 1L, nll)
  ord <- order(vals)[seq_len(min(3L, nrow(starts)))]
  best <- NULL
  for (i in ord) {
    st <- starts[i, ]
    if (length(free) == 1L) {
      o <- stats::optim(st, nll, method = "BFGS", control = control)
    } else {
      o <- stats::optim(st, nll, control = c(control, list(maxit = 2000)))
      o <- stats::optim(o$par, nll, method = "BFGS", control = control)
    }
    if (is.null(best) || o$value < best$value) best <- o
  }
  theta <- best$par
  names(theta) <- free
  est <- to_natural(theta, free, fixed)

  # Standard errors on the natural scale, from the Hessian there.
  nll_nat <- function(p) {
    q <- est
    q[free] <- p
    v <- suppressWarnings(atropos_nll(q[["alpha"]], q[["phi"]], q[["omega"]],
                                      cens))
    if (is.finite(v)) v else 1e300
  }
  vc <- tryCatch({
    h <- stats::optimHess(est[free], nll_nat)
    v <- solve(h)
    if (any(!is.finite(v)) || any(diag(v) <= 0)) stop("not positive")
    dimnames(v) <- list(free, free)
    v
  }, error = function(e) {
    matrix(NA_real_, length(free), length(free), dimnames = list(free, free))
  })
  se <- c(alpha = NA_real_, phi = NA_real_, omega = NA_real_)
  se[free] <- sqrt(pmax(diag(vc), 0))
  list(estimate = est, se = se, vcov = vc, loglik = -best$value,
       df = length(free), convergence = best$convergence)
}

# Starting values: a grid in alpha and omega / phi, with phi matching the
# sample mean (phi is a rate, so the mean is proportional to 1 / phi).
start_grid <- function(x, fixed, free) {
  a_grid <- if (is.null(fixed$alpha)) c(0.2, 0.5, 0.8) else fixed$alpha
  r_grid <- if (is.null(fixed$omega)) c(0.5, 5, 50) else NA_real_
  g <- expand.grid(alpha = a_grid, ratio = r_grid)
  xbar <- mean(x)
  rows <- lapply(seq_len(nrow(g)), function(i) {
    a <- g$alpha[i]
    r <- g$ratio[i]
    if (!is.null(fixed$phi)) {
      phi <- fixed$phi
      om <- if (!is.null(fixed$omega)) fixed$omega
            else if (phi > 0) r * phi else r / xbar
    } else if (!is.null(fixed$omega)) {
      om <- fixed$omega
      phi <- if (om == 0) (1 - a) / xbar else max(1 / xbar, 1e-8)
    } else {
      phi <- atropos_mean(a, 1, r) / xbar
      om <- r * phi
    }
    th <- c(alpha = stats::qlogis(a), phi = log(phi), omega = log(om))
    th[free]
  })
  out <- do.call(rbind, rows)
  colnames(out) <- free
  unique(out)
}

#' @export
print.atropos_fit <- function(x, digits = max(3L, getOption("digits") - 3L),
                              ...) {
  cat("Atropos maximum likelihood fit\n")
  cat("Model:", x$model, "\n")
  cat("Observations: ", x$n, cens_describe(x$data), "\n\n", sep = "")
  tab <- cbind(Estimate = x$estimate, `Std. Error` = x$se)
  print(tab, digits = digits, na.print = "")
  cat("\nLog-likelihood: ", format(x$loglik, digits = digits + 3L),
      " (df = ", x$df, ")\n", sep = "")
  if (nrow(x$models) > 1L) {
    cat("\nModels compared:\n")
    m <- x$models
    rownames(m) <- m$model
    print(m[, c("loglik", "df", "AIC")], digits = digits + 3L)
  }
  invisible(x)
}

#' @export
coef.atropos_fit <- function(object, ...) {
  object$estimate
}

#' @export
vcov.atropos_fit <- function(object, ...) {
  object$vcov
}

#' @export
logLik.atropos_fit <- function(object, ...) {
  structure(object$loglik, df = object$df, nobs = object$n, class = "logLik")
}

#' @export
nobs.atropos_fit <- function(object, ...) {
  object$n
}
