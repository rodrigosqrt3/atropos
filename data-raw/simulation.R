# Monte Carlo study of atropos_fit(): estimation, model choice and the
# likelihood ratio tests of the two boundaries.
#
# Run from the package root:
#   Rscript data-raw/simulation.R [workers]
# It writes data-raw/simulation-output/simulation_raw.rds (one row per fit,
# not in git) and inst/extdata/simulation_summary.csv (used by the
# "simulation" vignette). Progress is written to
# data-raw/simulation-output/progress.log, and an interrupted run resumes
# from the last finished chunk of 1000 fits.
#
# The Atropos family is a scale family (cX has parameters phi / c, omega / c),
# so phi = 1 in every scenario with no loss of generality.

args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1]) else
  max(1L, parallel::detectCores() - 1L)
outdir <- file.path("data-raw", "simulation-output")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

scenarios <- data.frame(
  scenario = c("interior", "wide", "gamma", "frullani", "exponential"),
  alpha = c(0.5, 0.3, 0.5, 0, 0),
  phi = 1,
  omega = c(9, 99, 0, 9, 0)
)
sizes <- c(50, 100, 250, 500, 1000)
censoring <- c(0, 0.3)   # proportion right-censored (type I, fixed time)
reps <- 1000

grid <- expand.grid(rep = seq_len(reps), cens = censoring, n = sizes,
                    s = seq_len(nrow(scenarios)))
grid$seed <- 20261213L + seq_len(nrow(grid))

one <- function(i) {
  g <- grid[i, ]
  sc <- scenarios[g$s, ]
  set.seed(g$seed)
  x <- ratropos(g$n, sc$alpha, sc$phi, sc$omega)
  if (g$cens > 0) {
    tc <- qatropos(1 - g$cens, sc$alpha, sc$phi, sc$omega)
    status <- as.numeric(x <= tc)
    x <- pmin(x, tc)
  } else {
    status <- NULL
  }
  t0 <- proc.time()[["elapsed"]]
  # a fit that takes longer than time_limit seconds is stopped and recorded
  # as failed, with its seed, so that it can be studied on its own
  setTimeLimit(elapsed = time_limit, transient = TRUE)
  f <- tryCatch(atropos_fit(x, status), error = function(e) e)
  setTimeLimit(elapsed = Inf)
  time <- proc.time()[["elapsed"]] - t0
  base <- data.frame(scenario = sc$scenario, n = g$n, cens = g$cens,
                     rep = g$rep, seed = g$seed, time = time)
  if (inherits(f, "error")) {
    return(cbind(base, ok = FALSE, error = conditionMessage(f)))
  }
  ll <- stats::setNames(f$models$loglik, f$models$model)
  se <- f$se[c("alpha", "phi", "omega")]
  cbind(base, ok = TRUE, model = f$model, convergence = f$convergence,
        alpha = f$estimate[["alpha"]], phi = f$estimate[["phi"]],
        omega = f$estimate[["omega"]],
        se_alpha = unname(se[1]), se_phi = unname(se[2]),
        se_omega = unname(se[3]),
        ll_atropos = max(ll), ll_gamma = ll[["gamma"]],
        ll_frullani = ll[["frullani"]], ll_exponential = ll[["exponential"]])
}

time_limit <- 60
chunk_size <- 1000
chunks <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) / chunk_size))
chunk_file <- function(k) file.path(outdir, sprintf("chunk_%03d.rds", k))
log_file <- file.path(outdir, "progress.log")

cl <- parallel::makeCluster(workers)
invisible(parallel::clusterCall(cl, function() {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  NULL
}))
parallel::clusterExport(cl, c("grid", "scenarios", "time_limit"))
t0 <- Sys.time()
# each chunk is saved as soon as it is done, and finished chunks are skipped,
# so an interrupted run can be resumed
for (k in seq_along(chunks)) {
  if (file.exists(chunk_file(k))) next
  res <- parallel::parLapplyLB(cl, chunks[[k]], one)
  saveRDS(res, chunk_file(k))
  cat(format(Sys.time()), " chunk ", k, "/", length(chunks), " done, ",
      sum(!vapply(res, `[[`, logical(1), "ok")), " failed\n", sep = "",
      file = log_file, append = TRUE)
}
parallel::stopCluster(cl)
message("finished in ", format(Sys.time() - t0, digits = 3))

res <- unlist(lapply(seq_along(chunks), function(k) readRDS(chunk_file(k))),
              recursive = FALSE)
all_names <- unique(unlist(lapply(res, names)))
res <- do.call(rbind, lapply(res, function(r) {
  r[setdiff(all_names, names(r))] <- NA
  r[all_names]
}))
saveRDS(res, file.path(outdir, "simulation_raw.rds"))
