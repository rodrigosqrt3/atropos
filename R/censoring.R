# Censored observations, shared by atropos_fit() and atropos_reg().
#
# A censoring object is a data frame with columns time1, time2 and code,
# coded as in survival::Surv(type = "interval"):
#   code 1: exact value time1
#   code 0: right censored, X > time1
#   code 2: left censored, X <= time1
#   code 3: interval censored, time1 < X <= time2 (time1 may be 0)

cens_new <- function(time1, time2, code) {
  data.frame(time1 = as.numeric(time1), time2 = as.numeric(time2),
             code = as.integer(code))
}

# From a numeric vector and optional 0/1 event indicators.
cens_from_x <- function(x, status) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)) ||
      any(x <= 0)) {
    stop("'x' must be a vector of positive finite numbers", call. = FALSE)
  }
  if (is.null(status)) {
    status <- rep(1, length(x))
  }
  if (length(status) != length(x) || anyNA(status) ||
      !all(status %in% c(0, 1))) {
    stop("'status' must be 0 or 1, one value per observation", call. = FALSE)
  }
  cens_new(x, NA_real_, status)
}

# From a survival::Surv object (right, left, interval or interval2).
cens_from_surv <- function(y) {
  type <- attr(y, "type")
  if (type == "right") {
    out <- cens_new(y[, 1L], NA_real_, y[, 2L])
  } else if (type == "left") {
    out <- cens_new(y[, 1L], NA_real_, ifelse(y[, 2L] == 1, 1L, 2L))
  } else if (type %in% c("interval", "interval2")) {
    out <- cens_new(y[, 1L], y[, 2L], y[, 3L])
  } else {
    stop("Surv() responses of type '", type, "' are not supported",
         call. = FALSE)
  }
  bad <- !is.finite(out$time1) |
    (out$code %in% c(0L, 3L) & out$time1 < 0) |
    (out$code %in% c(1L, 2L) & out$time1 <= 0) |
    (out$code == 3L & !(out$time2 > out$time1))
  if (any(bad)) {
    stop("the times must be positive (interval lower limits may be 0) ",
         "and finite", call. = FALSE)
  }
  out
}

# Per-observation log-likelihood. Parameters are scalars or one per row.
cens_loglik <- function(alpha, phi, omega, cens) {
  n <- nrow(cens)
  pr <- recycle(seq_len(n), alpha, phi, omega)
  a <- pr[[2L]]
  p <- pr[[3L]]
  o <- pr[[4L]]
  t1 <- cens$time1
  ll <- numeric(n)
  i <- which(cens$code == 1L)
  if (length(i)) ll[i] <- datropos(t1[i], a[i], p[i], o[i], log = TRUE)
  i <- which(cens$code == 0L)
  if (length(i)) {
    ll[i] <- patropos(t1[i], a[i], p[i], o[i], lower.tail = FALSE,
                      log.p = TRUE)
  }
  i <- which(cens$code == 2L)
  if (length(i)) ll[i] <- patropos(t1[i], a[i], p[i], o[i], log.p = TRUE)
  i <- which(cens$code == 3L)
  if (length(i)) {
    ll[i] <- log_interval_prob(t1[i], cens$time2[i], a[i], p[i], o[i])
  }
  ll
}

# log P(l < X <= u), taking the difference on the scale of the smaller tail
# to avoid cancellation.
log_interval_prob <- function(l, u, a, p, o) {
  lFu <- patropos(u, a, p, o, log.p = TRUE)
  lFl <- patropos(l, a, p, o, log.p = TRUE)
  lSl <- patropos(l, a, p, o, lower.tail = FALSE, log.p = TRUE)
  lSu <- patropos(u, a, p, o, lower.tail = FALSE, log.p = TRUE)
  low <- lFu <= log(0.5)
  out <- numeric(length(l))
  d_low <- lFu - lFl
  d_up <- lSl - lSu
  out[low] <- lFu[low] + log1mexp(d_low[low])
  out[!low] <- lSl[!low] + log1mexp(d_up[!low])
  out[l == 0] <- lFu[l == 0]
  out[is.infinite(u)] <- lSl[is.infinite(u)]
  out
}

# A positive value per observation, for starting values: the value itself,
# the midpoint of an interval, the bound of a censored value.
cens_center <- function(cens) {
  v <- cens$time1
  i <- cens$code == 3L
  v[i] <- ifelse(is.finite(cens$time2[i]), (cens$time1[i] + cens$time2[i]) / 2,
                 cens$time1[i])
  i <- cens$code == 2L
  v[i] <- cens$time1[i] / 2
  v[v <= 0] <- min(v[v > 0])
  v
}

# Number of observations that carry information beyond "X > 0".
cens_informative <- function(cens) {
  sum(cens$code != 0L | cens$time1 > 0)
}

cens_describe <- function(cens) {
  k <- c(exact = sum(cens$code == 1L), right = sum(cens$code == 0L),
         left = sum(cens$code == 2L), interval = sum(cens$code == 3L))
  if (k[["exact"]] == nrow(cens)) {
    return("")
  }
  labs <- c(exact = "exact", right = "right-censored",
            left = "left-censored", interval = "interval-censored")
  k <- k[k > 0]
  paste0(" (", paste(k, labs[names(k)], collapse = ", "), ")")
}
