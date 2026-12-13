# Summarises data-raw/simulation-output/simulation_raw.rds (written by
# data-raw/simulation.R) into the two tables read by the "simulation"
# vignette:
#   inst/extdata/simulation_summary.csv  one row per scenario, n, censoring
#   inst/extdata/simulation_lrt.csv      quantiles of the boundary LRTs
# Run from the package root: Rscript data-raw/simulation-summary.R

raw <- readRDS(file.path("data-raw", "simulation-output", "simulation_raw.rds"))
truth <- data.frame(
  scenario = c("interior", "wide", "gamma", "frullani", "exponential"),
  alpha0 = c(0.5, 0.3, 0.5, 0, 0), phi0 = 1, omega0 = c(9, 99, 0, 9, 0)
)
raw <- merge(raw, truth, by = "scenario")
# likelihood ratio statistics of each boundary against the closed family;
# tiny negative values are optimiser noise
raw$lrt_gamma <- pmax(0, 2 * (raw$ll_atropos - raw$ll_gamma))
raw$lrt_frullani <- pmax(0, 2 * (raw$ll_atropos - raw$ll_frullani))
raw$lrt_exponential <- pmax(0, 2 * (raw$ll_atropos - raw$ll_exponential))
aic <- with(raw, cbind(atropos = 6 - 2 * ll_atropos,
                       gamma = 4 - 2 * ll_gamma,
                       frullani = 4 - 2 * ll_frullani,
                       exponential = 2 - 2 * ll_exponential))
raw$aic_model <- colnames(aic)[max.col(-aic, ties.method = "last")]

# critical values at level 5%: chi-square with 1 df, and the 50:50 mixture
# of chi-square with 0 and 1 df (Self and Liang 1987, case 5)
crit_chi1 <- stats::qchisq(0.95, 1)
crit_mix <- stats::qchisq(0.90, 1)

cover <- function(est, se, true) {
  ok <- is.finite(se)
  mean(abs(est[ok] - true) <= 1.96 * se[ok])
}
summ <- do.call(rbind, lapply(
  split(raw, list(raw$scenario, raw$n, raw$cens), drop = TRUE),
  function(r) {
    ok <- r[r$ok, ]
    data.frame(
      scenario = r$scenario[1], n = r$n[1], cens = r$cens[1],
      reps = nrow(r), failed = sum(!r$ok),
      time_mean = mean(r$time), time_max = max(r$time),
      mle_atropos = mean(ok$model == "atropos"),
      mle_gamma = mean(ok$model == "gamma"),
      mle_frullani = mean(ok$model == "frullani"),
      mle_exponential = mean(ok$model == "exponential"),
      aic_atropos = mean(ok$aic_model == "atropos"),
      aic_gamma = mean(ok$aic_model == "gamma"),
      aic_frullani = mean(ok$aic_model == "frullani"),
      aic_exponential = mean(ok$aic_model == "exponential"),
      alpha_bias = mean(ok$alpha - ok$alpha0),
      alpha_rmse = sqrt(mean((ok$alpha - ok$alpha0)^2)),
      phi_bias = mean(ok$phi - ok$phi0),
      phi_rmse = sqrt(mean((ok$phi - ok$phi0)^2)),
      phi_median = stats::median(ok$phi),
      omega_median = stats::median(ok$omega),
      omega_mad = stats::mad(ok$omega),
      cover_alpha = cover(ok$alpha, ok$se_alpha, ok$alpha0),
      cover_phi = cover(ok$phi, ok$se_phi, ok$phi0),
      cover_omega = cover(ok$omega, ok$se_omega, ok$omega0),
      se_available = mean(is.finite(ok$se_alpha) & is.finite(ok$se_omega)),
      rej_gamma_chi1 = mean(ok$lrt_gamma > crit_chi1),
      rej_gamma_mix = mean(ok$lrt_gamma > crit_mix),
      rej_frullani_chi1 = mean(ok$lrt_frullani > crit_chi1),
      rej_frullani_mix = mean(ok$lrt_frullani > crit_mix),
      rej_exponential_chi2 = mean(ok$lrt_exponential > stats::qchisq(0.95, 2)),
      lrt_gamma_zero = mean(ok$lrt_gamma < 1e-6),
      lrt_frullani_zero = mean(ok$lrt_frullani < 1e-6)
    )
  }))
summ <- summ[order(match(summ$scenario, truth$scenario), summ$cens, summ$n), ]
rownames(summ) <- NULL

probs <- c(0.5, 0.75, 0.9, 0.95, 0.99)
lrt <- do.call(rbind, lapply(
  split(raw[raw$ok, ], list(raw$scenario[raw$ok], raw$n[raw$ok],
                            raw$cens[raw$ok]), drop = TRUE),
  function(r) {
    rbind(
      data.frame(scenario = r$scenario[1], n = r$n[1], cens = r$cens[1],
                 test = "gamma", prob = probs,
                 quantile = stats::quantile(r$lrt_gamma, probs, names = FALSE)),
      data.frame(scenario = r$scenario[1], n = r$n[1], cens = r$cens[1],
                 test = "frullani", prob = probs,
                 quantile = stats::quantile(r$lrt_frullani, probs,
                                            names = FALSE)))
  }))
lrt <- lrt[lrt$scenario %in% c("gamma", "frullani") & lrt$test == lrt$scenario, ]
lrt <- lrt[order(lrt$scenario, lrt$cens, lrt$n, lrt$prob), ]
rownames(lrt) <- NULL

dir.create(file.path("inst", "extdata"), showWarnings = FALSE,
           recursive = TRUE)
write.csv(summ, file.path("inst", "extdata", "simulation_summary.csv"),
          row.names = FALSE)
write.csv(lrt, file.path("inst", "extdata", "simulation_lrt.csv"),
          row.names = FALSE)
