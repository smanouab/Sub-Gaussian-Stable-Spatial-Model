ctrl <- sgs_control(K_em = 300, K_lik = 1000, K_se = 2000,
                    min_iter = 20, max_iter = 25)

test_that("sgs_control validates its arguments", {
  d <- sgs_control()
  expect_identical(d$K_lik, 20000); expect_identical(d$K_se, 2e+05)
  expect_null(d$K_em)
  expect_identical(c(d$min_iter, d$max_iter, d$tol), c(40, 200, 5e-3))
  expect_identical(c(d$alpha_min, d$alpha_max, d$alpha_ref), c(0.30, 1.98, 1.998))
  expect_error(sgs_control(min_iter = 10))
  expect_error(sgs_control(max_iter = 30, min_iter = 40))
  expect_error(sgs_control(alpha_ref = 2))
  expect_error(sgs_control(K_lik = -1))
})

test_that("the six specifications are defined", {
  expect_named(SPECS, c("SAR", "SEM", "SDM", "SDEM", "SAC", "GNS"))
  expect_true(all(sapply(SPECS, function(s) identical(names(s), c("durbin", "use_rho", "use_lambda")))))
  expect_true(all(SPECS$GNS))
})

test_that("make_data prepares the data", {
  W <- rook_W(3); set.seed(1)
  X <- cbind(a = rnorm(9), b = rnorm(9)); Y <- matrix(rnorm(9 * 4), 9, 4)
  d <- make_data(Y, X, W)
  expect_identical(c(d$n, d$m, d$p), c(9L, 4L, 2L))
  expect_identical(d$neff, 8L)
  expect_identical(d$xnames, c("a", "b"))
  expect_equal(dim(d$X), c(9L, 2L, 4L))
  expect_equal(d$WY, W %*% Y)
  expect_equal(d$hi, 1 - 1e-3)
  expect_identical(make_data(Y, X, W, tfe = FALSE)$neff, 9L)
  expect_identical(make_data(Y, unname(X), W)$xnames, c("x1", "x2"))
  expect_error(make_data(Y, X, 2 * W))
  expect_error(make_data(Y, X[1:5, ], W))
})

test_that("rook_W is a row-standardised contiguity matrix", {
  W <- rook_W(3)
  expect_equal(rowSums(W), rep(1, 9))
  expect_equal(unname(rowSums(W > 0)), c(2, 3, 2, 3, 4, 3, 2, 3, 2))
  expect_true(all(diag(W) == 0))
})

test_that("sim_panel is reproducible and returns the truth", {
  a <- sim_panel("GNS", 1.6, k = 4, m = 6, seed = 3)
  b <- sim_panel("GNS", 1.6, k = 4, m = 6, seed = 3)
  expect_identical(a, b)
  expect_equal(dim(a$dat$Y), c(16L, 6L))
  expect_named(a$truth, c("beta_x1", "beta_x2", "gamma_Wx1", "gamma_Wx2",
                          "rho", "lambda", "sigma2", "alpha"))
  expect_true(a$dat$tfe)
  g <- sim_panel("SAR", 2, k = 3, m = 4, seed = 1, tfe = FALSE)
  expect_identical(g$S, rep(1, 4)); expect_identical(g$mu, rep(0.5, 4))
  expect_named(g$truth, c("beta_x1", "beta_x2", "mu", "rho", "sigma2", "alpha"))
  expect_false(g$dat$tfe)
  expect_error(sim_panel("XYZ", 1.6))
})

test_that("the likelihood with replication effects is the likelihood of H'y", {
  s <- sim_panel("GNS", 1.6, k = 4, m = 8, seed = 3); d <- s$dat; n <- d$n; m <- d$m
  set.seed(4)
  H  <- qr.Q(qr(cbind(1, matrix(rnorm(n * (n - 1)), n))))[, -1]   # orthonormal basis of 1^perp
  Wt <- t(H) %*% d$W %*% H
  U0 <- runif(3000, 0, pi); V0 <- rexp(3000)
  XdL <- XdL_of(d, TRUE)
  lse <- function(M) { mx <- apply(M, 1, max); mx + log(rowSums(exp(M - mx))) }
  for (th in list(list(beta = c(.8, -.3), gamma = c(.2, .1), mu = 0, rho = .3, lambda = -.2, sigma2 = 1.3, alpha = 1.5),
                  list(beta = c(1, -.5), gamma = c(.6, -.4), mu = 0, rho = .6, lambda = .3, sigma2 = .7, alpha = 1.9))) {
    qt <- sapply(1:m, function(j) { yt <- t(H) %*% d$Y[, j]; Xt <- t(H) %*% XdL[[j]]
      e <- (diag(n - 1) - th$lambda * Wt) %*% ((diag(n - 1) - th$rho * Wt) %*% yt - Xt %*% c(th$beta, th$gamma)); sum(e^2) })
    Sk <- rps_from(U0, V0, th$alpha / 2); Sk <- Sk[is.finite(Sk) & Sk > 0]
    lw <- -((n - 1) / 2) * matrix(log(2 * pi * th$sigma2 * Sk), m, length(Sk), byrow = TRUE) - tcrossprod(qt, 1 / Sk) / (2 * th$sigma2)
    direct <- m * (determinant(diag(n - 1) - th$rho * Wt)$modulus + determinant(diag(n - 1) - th$lambda * Wt)$modulus) +
      sum(lse(lw) - log(length(Sk)))
    expect_equal(ll_hat(th, d, XdL, U0, V0), as.numeric(direct), tolerance = 1e-9)
    # Gaussian case
    th$alpha <- 2
    direct_g <- m * (determinant(diag(n - 1) - th$rho * Wt)$modulus + determinant(diag(n - 1) - th$lambda * Wt)$modulus) -
      (n - 1) * m / 2 * log(2 * pi * th$sigma2) - sum(qt) / (2 * th$sigma2)
    expect_equal(ll_gauss(th, d, XdL), as.numeric(direct_g), tolerance = 1e-9)
    expect_identical(ll_hat(th, d, XdL, U0, V0), ll_gauss(th, d, XdL))
  }
})

test_that("residuals follow the definition of the model", {
  s <- sim_panel("GNS", 1.6, k = 3, m = 4, seed = 2, tfe = FALSE); d <- s$dat
  th <- list(beta = c(1, -0.5), gamma = c(0.6, -0.4), mu = 0.5, rho = 0.5, lambda = -0.4, sigma2 = 1, alpha = 1.6)
  XdL <- XdL_of(d, TRUE)
  expect_equal(dim(XdL[[1]]), c(9L, 4L))
  R <- resid_sgs(th, d, XdL)
  # at the true parameters the residuals are sqrt(S_j) * N(0, sigma2) draws
  j <- 2; n <- d$n
  Rj <- (diag(n) - th$lambda * d$W) %*% ((diag(n) - th$rho * d$W) %*% d$Y[, j] - XdL[[j]] %*% c(th$beta, th$gamma)) - th$mu
  expect_equal(R[, j], as.numeric(Rj))
  # replication effects: centred residuals
  d2 <- make_data(d$Y, d$X, d$W, tfe = TRUE)
  expect_equal(colMeans(resid_sgs(th, d2, XdL)), rep(0, 4), tolerance = 1e-12)
})

test_that("gauss_fit maximises the Gaussian likelihood", {
  s <- sim_panel("SAC", 2, k = 5, m = 12, seed = 5)
  g <- gauss_fit(s$dat, SPECS$SAC)
  expect_equal(g$theta$alpha, 2)
  th <- g$theta
  expect_equal(g$ll, ll_gauss(th, s$dat, g$XdL))
  for (dl in c(-0.02, 0.02)) {
    th2 <- th; th2$rho <- th$rho + dl
    expect_lt(ll_gauss(th2, s$dat, g$XdL), g$ll)
  }
  expect_lt(abs(th$rho - 0.5), 0.2)
  expect_lt(max(abs(th$beta - c(1, -0.5))), 0.2)
})

test_that("fit_model returns the documented structure and is reproducible", {
  s <- sim_panel("SAR", 1.6, k = 4, m = 8, seed = 1)
  f1 <- fit_model(s$dat, "SAR", seed = 1, control = ctrl)
  f2 <- fit_model(s$dat, "SAR", seed = 1, control = ctrl)
  f1$time <- f2$time <- NULL
  expect_identical(f1, f2)
  expect_true(all(c("name", "spec", "th", "ll", "ll_starts", "starts", "n_iter", "converged", "ess",
                    "gauss", "LR", "AIC", "AIC_gauss", "npar", "se", "vcov", "postS", "xnames", "tfe") %in% names(f1)))
  expect_identical(rownames(f1$se), c("beta_x1", "beta_x2", "rho", "log_sigma2", "alpha"))
  expect_identical(dimnames(f1$vcov), list(rownames(f1$se), rownames(f1$se)))
  expect_gte(f1$LR, 0)
  expect_equal(f1$LR, max(0, 2 * (f1$ll - f1$gauss$ll)))
  expect_identical(f1$npar, 5)
  expect_equal(f1$AIC, -2 * f1$ll + 2 * 5)
  expect_equal(dim(f1$postS), c(8L, 2L))
  expect_true(f1$th$alpha > 0.3 && f1$th$alpha <= 1.998)
  expect_identical(f1$th$lambda, 0); expect_identical(f1$th$gamma, numeric(0))
  expect_lte(f1$n_iter, 25)
  # without a seed and without standard errors
  set.seed(10); f3 <- fit_model(s$dat, "SAR", se = FALSE, control = ctrl)
  expect_null(f3$se); expect_null(f3$vcov)
  expect_error(fit_model(s$dat, "ABC", control = ctrl))
})

test_that("several starting values are used when rho and lambda are both present", {
  s <- sim_panel("SAC", 1.7, k = 4, m = 8, seed = 2, tfe = FALSE)
  f <- fit_model(s$dat, "SAC", seed = 3, control = ctrl)
  expect_length(f$ll_starts, 3L)
  expect_equal(f$ll, max(f$ll_starts))
  expect_identical(rownames(f$se), c("beta_x1", "beta_x2", "mu", "rho", "lambda", "log_sigma2", "alpha"))
  tab <- summary_table(list(SAC = f))
  expect_identical(colnames(tab), c("rho", "lambda", "sigma2", "alpha", "ll_SGS", "ll_Gauss", "LR",
                                    "AIC_SGS", "AIC_Gauss", "iter", "converged", "start_spread"))
  expect_gte(tab[1, "start_spread"], 0)
})

test_that("effects, their standard errors and the tests are consistent", {
  W <- rook_W(4)
  th <- list(beta = c(1, -0.5), gamma = c(0.6, -0.4), rho = 0.5)
  e <- effects_sgs(th, W, c("a", "b"))
  expect_equal(e["direct", ] + e["indirect", ], e["total", ])
  # row-standardised W: total effect = (beta + gamma) / (1 - rho)
  expect_equal(unname(e["total", ]), (th$beta + th$gamma) / (1 - th$rho))
  expect_equal(spatial_effects(th$beta, th$gamma, th$rho, W, c("a", "b")), e)
  e0 <- spatial_effects(c(2, 3), numeric(0), 0, W)
  expect_equal(unname(e0["direct", ]), c(2, 3)); expect_equal(unname(e0["indirect", ]), c(0, 0))

  s <- sim_panel("SAR", 1.6, k = 4, m = 8, seed = 1)
  f0 <- fit_model(s$dat, "SAR", seed = 1, control = ctrl)
  f1 <- fit_model(s$dat, "SDM", seed = 1, control = ctrl)
  es <- effects_se(f0, s$dat$W)
  expect_identical(names(es), c("effect", "covariate", "est", "se", "z"))
  expect_equal(nrow(es), 6L)
  expect_equal(es$est, as.vector(effects_sgs(f0$th, s$dat$W, s$dat$xnames)))
  expect_true(all(es$se > 0))
  f0n <- f0; f0n$vcov <- NULL
  expect_error(effects_se(f0n, s$dat$W))
  lr <- lr_test(f0, f1)
  expect_identical(lr$df, 2)
  expect_equal(lr$LR, 2 * (f1$ll - f0$ll))
  expect_error(lr_test(f1, f0))
  expect_error(lr_test(f0, f0))
  tg <- test_gaussian(f0)
  expect_equal(tg$critical, qchisq(0.90, 1))
  expect_identical(tg$reject, f0$LR > tg$critical)
  expect_true(tg$p >= 0 && tg$p <= 1)
})

test_that("posterior medians of the mixing variables flag dispersed replications", {
  s <- sim_panel("SAR", 1.3, k = 5, m = 12, seed = 7)
  XdL <- XdL_of(s$dat, FALSE)
  th <- list(beta = c(1, -0.5), gamma = numeric(0), mu = 0, rho = 0.5, lambda = 0, sigma2 = 1, alpha = 1.3)
  set.seed(1); U0 <- runif(5000, 0, pi); V0 <- rexp(5000)
  ps <- post_S(th, s$dat, XdL, U0, V0)
  expect_identical(colnames(ps), c("S_med", "E_invS"))
  expect_gt(cor(log(ps[, "S_med"]), log(s$S)), 0.8)
  th$alpha <- 1.998
  expect_equal(unname(post_S(th, s$dat, XdL, U0, V0)[, 1]), rep(1, 12))
})
