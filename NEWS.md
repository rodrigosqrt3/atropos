# atropos 0.0.0.9000

* First version: density, distribution, quantile, hazard and random
  generation functions (`datropos()`, `patropos()`, `qatropos()`,
  `hatropos()`, `ratropos()`), moments and the Laplace transform.
* `atropos_fit()`: maximum likelihood fit with right, left and interval
  censoring (numeric values with a status, or `survival::Surv()` objects) and
  the boundary models (Gamma, Frullani exponential, exponential).
* `atropos_reg()`: mean regression with `summary()`, `predict()`,
  `residuals()` and `simulate()` methods.
* `atropos_rate_density()`: the distribution of the rates in the
  representation of the Atropos distribution as a mixture of exponential
  distributions.
* `dinosaur_genera`: observed ranges of 1296 dinosaur genera from the
  Paleobiology Database, with the vignette `vignette("dinosaurs")` on
  Van Valen's law of constant extinction.
* `vignette("simulation")`: a Monte Carlo study of `atropos_fit()` (50,000
  fits), with estimation, model choice by AIC and the likelihood ratio tests
  of the Gamma and Frullani boundaries. The vignette reads precomputed
  tables; the study itself is in `data-raw/`.
