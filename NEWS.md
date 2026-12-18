# SGSspatial 0.1.0

* Initial release.
* Monte Carlo ECM estimation of sub-Gaussian stable spatial models (SAR,
  SEM, SDM, SDEM, SAC, GNS) for replicated and panel data, with
  replication-specific effects (`make_data()`, `fit_model()`).
* Standard errors, direct and indirect effects, likelihood ratio tests
  (`std_errors()`, `effects_sgs()`, `effects_se()`, `lr_test()`,
  `test_gaussian()`).
* Bayesian SAR and SDM models with an Elastic Net prior for continuous
  responses and disease counts (`bsgs_en()`, `summ()`, `waic_pois()`,
  `rhat()`).
* Data sets `covid_panels` and `mayotte`.
