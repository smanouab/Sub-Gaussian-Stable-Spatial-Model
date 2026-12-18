# SGSspatial

Spatial econometric models with sub-Gaussian alpha-stable errors, for
heavy-tailed data observed on a fixed set of spatial units over several
replications or periods, and for disease counts.

## Main features

* `make_data()` and `fit_model()`: Monte Carlo ECM estimation of the general
  nesting spatial model and of its special cases (SAR, SEM, SDM, SDEM, SAC),
  with replication-specific effects, the corresponding Gaussian fit and
  standard errors.
* `summary_table()`, `lr_test()`, `test_gaussian()`: model comparison,
  likelihood ratio tests between nested specifications and test of the
  Gaussian model.
* `effects_sgs()`, `effects_se()`: direct, indirect and total effects with
  delta-method standard errors.
* `bsgs_en()`: Bayesian SAR and SDM models with stable random effects and an
  Elastic Net prior, for continuous responses and Poisson counts; `summ()`,
  `waic_pois()` and `rhat()` summarise the output.
* `sim_panel()`: simulation of panels; data sets `covid_panels` and
  `mayotte`.

## Installation

```r
install.packages("SGSspatial")
```

## Example

```r
library(SGSspatial)

# Simulated panel: 25 units on a grid, 16 periods, alpha = 1.5
s <- sim_panel("SDM", alpha = 1.5, k = 5, m = 16, seed = 2026)

# Reduced numbers of draws, for a quick illustration
ctrl <- sgs_control(K_em = 500, K_lik = 4000, K_se = 20000,
                    min_iter = 20, max_iter = 60)
fit <- fit_model(s$dat, "SDM", seed = 1, control = ctrl)

fit$se                       # estimates and standard errors
test_gaussian(fit)           # test of alpha = 2
effects_se(fit, s$dat$W)     # direct, indirect and total effects
```

See `vignette("SGSspatial")` for a complete walk-through.

## Reference

Manou-Abi, S. M., Atchade, N., Ayecoro, M. C. and Kpatinvo, P. (2026).
Sub-Gaussian stable spatial modelling: general nesting structures, EM
estimation and regularization. Preprint.
