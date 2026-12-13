
# atropos

[![R-CMD-check](https://github.com/rodrigosqrt3/atropos/actions/workflows/r.yml/badge.svg)](https://github.com/rodrigosqrt3/atropos/actions/workflows/r.yml)
 
[![codecov](https://codecov.io/gh/rodrigosqrt3/atropos/branch/main/graph/badge.svg)](https://app.codecov.io/gh/rodrigosqrt3/atropos)

The Atropos distribution for positive data: lifetimes, durations,
waiting times, sizes.

An Atropos variable is a Gamma variable whose rate is itself random. The
same law is a mixture of exponential distributions, so it describes a
population whose members each have a constant hazard but different ones:
the population hazard decreases with time. The family has three
parameters ($\alpha$, $\varphi$, $\omega$) and contains the Gamma
distribution ($\omega = 0$), the Frullani exponential distribution of
Baker (2014) ($\alpha = 0$) and the exponential distribution
($\alpha = \omega = 0$).

The package provides:

- the four functions R has for every distribution, `datropos()`,
  `patropos()`, `qatropos()` and `ratropos()`, plus the hazard
  `hatropos()`;
- moments, the Laplace transform and the distribution of the mixing
  rates;
- `atropos_fit()`: maximum likelihood with right, left and interval
  censoring, comparing the full model with its three boundary cases;
- `atropos_reg()`: regression on the mean, with `predict()`,
  `residuals()` and `simulate()` methods;
- `dinosaur_genera`: the observed ranges of 1296 dinosaur genera.

## Installation

The development version, from GitHub or from R-universe:

``` r
# install.packages("remotes")
remotes::install_github("rodrigosqrt3/atropos")

install.packages("atropos", repos = c("https://rodrigosqrt3.r-universe.dev",
                                      "https://cloud.r-project.org"))
```

## The distribution

Let $T$ be a random rate on the interval $(\varphi, \varphi + \omega)$
such that $T^\alpha$ is uniform on
$(\varphi^\alpha, (\varphi + \omega)^\alpha)$, and, given $T = t$, let
$X$ have a Gamma distribution with shape $1 - \alpha$ and rate $t$. Then
$X$ is an Atropos variable with parameters $0 < \alpha < 1$,
$\varphi \ge 0$ and $\omega > 0$. Equivalently, $X = G / T$, with $G$ a
Gamma variable of shape $1 - \alpha$ and rate 1, independent of $T$.

Tying the Gamma shape to the power of the mixing law makes the density
elementary. With $D = (\varphi + \omega)^\alpha - \varphi^\alpha$, the
density is

``` math
f(x) = \frac{\alpha}{\Gamma(1 - \alpha)  D} 
  \frac{e^{-\varphi x} - e^{-(\varphi + \omega) x}}{x^{1 + \alpha}}
  \qquad x > 0
```

and the survival function has the closed form

``` math
P(X > x) = \frac{1}{D}\left\{
  \frac{e^{-\varphi x} - e^{-(\varphi + \omega) x}}{\Gamma(1 - \alpha)  x^{\alpha}}
  - \varphi^\alpha  Q(1 - \alpha, \varphi x)
  + (\varphi + \omega)^\alpha  Q(1 - \alpha, (\varphi + \omega) x)
  \right\}
```

where $Q$ is the regularised upper incomplete Gamma function. The
Laplace transform and the mean are

``` math
E\left(e^{-sX}\right) = \frac{(\varphi + \omega + s)^\alpha - (\varphi + s)^\alpha}{D}
\qquad
E(X) = \frac{\alpha \left\{\varphi^{\alpha - 1} - (\varphi + \omega)^{\alpha - 1}\right\}}{D}
```

and the moments of every real order are known in closed form
(`atropos_moment()`).

What the parameters do:

- $\varphi$ is a rate. If $X$ has parameters
  $(\alpha, \varphi, \omega)$, then $cX$ has parameters
  $(\alpha, \varphi / c, \omega / c)$.
- $\omega$ is the width of the range of rates. The hazard of $X$
  decreases, from infinity at zero to $\varphi$, because the members
  with high rates leave the population first.
- $\alpha$ sets how the rates are spread over that range, and the shape
  near zero: the density is unbounded at zero when $\alpha > 0$.
- If $\varphi > 0$, the right tail is exponential and every moment
  exists. If $\varphi = 0$, the tail is a power law,
  $P(X > x) \sim x^{-\alpha} / \lbrace \Gamma(1 - \alpha) \omega^\alpha \rbrace$.

The family contains three known laws as limits, which the package
accepts as parameter values when $\varphi > 0$:

| Parameters | Law |
|----|----|
| $\omega = 0$ | Gamma, shape $1 - \alpha$ and rate $\varphi$ |
| $\alpha = 0$ | Frullani exponential (Baker 2014): an exponential with a log-uniform rate on $(\varphi, \varphi + \omega)$ |
| $\alpha = \omega = 0$ | exponential with rate $\varphi$ |

## In R

The functions work like `dgamma()` or `pweibull()`: vectorised, with
`log`, `lower.tail` and `log.p` arguments. The parameters are given in
the order ($\alpha$, $\varphi$, $\omega$), as `alpha`, `phi` and
`omega`. `ratropos()` draws $G / T$ directly, so it is exact.

``` r
library(atropos)

# P(X > x) on a log scale: a straight line is the exponential distribution;
# the other members of the family bend upwards (decreasing hazard)
x <- seq(0, 6, length.out = 400)
pars <- list(c(0, 1, 0), c(0, 1, 9), c(0.5, 1, 9), c(0.8, 0.5, 2))
S <- sapply(pars, function(p) patropos(x, p[1], p[2], p[3], lower.tail = FALSE))
matplot(x, S, type = "l", lty = 1:4, lwd = 2, col = 1, log = "y",
        ylim = c(1e-3, 1), xlab = "x", ylab = "P(X > x)")
legend("topright", bty = "n", lwd = 2, lty = 1:4,
       c("exponential (0, 1, 0)", "Frullani (0, 1, 9)",
         "Atropos (0.5, 1, 9)", "Atropos (0.8, 0.5, 2)"))
```

![](man/figures/README-survival-1.png)<!-- -->

``` r

set.seed(1)
y <- ratropos(5, alpha = 0.5, phi = 1, omega = 9)
y
#> [1] 0.574951351 0.001643101 0.008718634 0.023542858 0.168355928
patropos(1, alpha = 0.5, phi = 1, omega = 9)
#> [1] 0.976759
qatropos(c(0.25, 0.5, 0.75), alpha = 0.5, phi = 1, omega = 9)
#> [1] 0.01182939 0.05478551 0.17390120
atropos_mean(alpha = 0.5, phi = 1, omega = 9)
#> [1] 0.1581139
```

## Fitting

`atropos_fit()` takes a vector of values, a vector with a censoring
indicator, or a `survival::Surv()` object of any of the types right,
left, interval and interval2.

``` r
set.seed(2)
x <- ratropos(500, alpha = 0.5, phi = 1, omega = 9)
status <- as.numeric(x <= 0.3)     # values above 0.3 are right-censored
fit <- atropos_fit(pmin(x, 0.3), status)
fit
#> Atropos maximum likelihood fit
#> Model: atropos 
#> Observations: 500 (419 exact, 81 right-censored)
#> 
#>       Estimate Std. Error
#> alpha   0.5051    0.03465
#> phi     1.3001    0.86247
#> omega   5.7992    4.41611
#> 
#> Log-likelihood: 544.3844 (df = 3)
#> 
#> Models compared:
#>               loglik df        AIC
#> atropos     544.3844  3 -1082.7688
#> gamma       544.0898  2 -1084.1795
#> frullani    510.2103  2 -1016.4206
#> exponential 437.1676  1  -872.3352
```

## Regression

`atropos_reg()` models the mean with a link function and keeps the shape
common to all observations.

``` r
set.seed(3)
d <- data.frame(z = runif(400))
d$y <- ratropos(400, alpha = 0.5, phi = exp(-d$z), omega = 9 * exp(-d$z))
reg <- atropos_reg(y ~ z, data = d)
coef(reg)
#> (Intercept)           z 
#>  -2.0610382   0.9881358
```

Here the rate parameters are divided by $e^{z}$, so the mean is
multiplied by $e^{z}$ and the coefficient of `z` is close to 1.

## Example: dinosaur genera

The vignette `vignette("dinosaurs", package = "atropos")` fits the
distribution to the ranges of dinosaur genera, with the dating
uncertainty as interval censoring and the end-Cretaceous extinction as
right censoring, and uses it to test Van Valen’s (1973) law of constant
extinction.

## How well the fit works

The vignette `vignette("simulation", package = "atropos")` reports a
Monte Carlo study of `atropos_fit()`, with 50,000 fits: the accuracy of
the estimates, how often AIC picks the right model, and the size of the
likelihood ratio tests of the Gamma and Frullani boundaries. It also
shows where the fit needs care: near the Gamma boundary, and under heavy
right censoring.

## Where the distribution comes from

The Atropos distribution started as an exercise in a Probability course
of the MSc in Statistics at the Universidade Federal do Rio Grande do
Sul (UFRGS), Brazil, in 2025: pick an integral from the table of
Gradshteyn and Ryzhik and turn it into a probability distribution. It
was developed in a Survival Analysis course later that year, as a model
for lifetimes with censoring, and from there into this package.

I thank Prof. Guilherme Pumi for his help in developing the distribution
and for proposing the exercise, which was great fun, and Prof. Silvana
Schneider for her suggestions on adapting it to survival analysis.

The derivation was independent, and only later did it turn out that the
same law appears in the simulation of tempered stable Ornstein-Uhlenbeck
processes, as the law of the jumps (Zhang 2011; Sabino and Cufaro
Petroni 2022), and its $\alpha = 0$ boundary is the Frullani exponential
distribution of Baker (2014). The package adds what a statistical
analysis needs: the distribution and quantile functions, moments,
likelihood inference with censoring, and regression.

## References

Baker, R. (2014). Properties and applications of some distributions
derived from Frullani’s integral. arXiv:1408.3490.

Sabino, P. and Cufaro Petroni, N. (2022). Fast simulation of tempered
stable Ornstein-Uhlenbeck processes. *Computational Statistics*, 37,
2517–2551.

Van Valen, L. (1973). A new evolutionary law. *Evolutionary Theory*, 1,
1–30.

Zhang, S. (2011). Exact simulation of tempered stable Ornstein-Uhlenbeck
processes. *Journal of Statistical Computation and Simulation*, 81(11),
1533–1544.
