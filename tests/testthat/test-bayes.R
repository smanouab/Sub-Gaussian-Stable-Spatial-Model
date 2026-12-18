test_that("bsgs_en returns the documented structure (continuous response)", {
  W <- rook_W(4); set.seed(1)
  X <- cbind(x1 = rnorm(16), x2 = rnorm(16))
  Y <- matrix(rnorm(16 * 3), 16, 3)
  set.seed(2); f1 <- bsgs_en(Y, X, W, alpha_fixed = 1.7, niter = 150, burn = 50, thin = 2, verbose = 0)
  set.seed(2); f2 <- bsgs_en(Y, X, W, alpha_fixed = 1.7, niter = 150, burn = 50, thin = 2, verbose = 0)
  expect_identical(f1, f2)
  expect_identical(colnames(f1$par), c("beta1", "beta2", "gamma1", "gamma2", "mu", "rho", "sigma2", "alpha"))
  expect_equal(dim(f1$par), c(50L, 8L))
  expect_identical(colnames(f1$hyp), c("l1sq_g1", "l1sq_g2", "l2_g1", "l2_g2"))
  expect_equal(dim(f1$S), c(50L, 3L))
  expect_null(f1$eta)
  expect_true(all(f1$par[, "alpha"] == 1.7))
  expect_true(all(abs(f1$par[, "rho"]) < 0.99)); expect_true(all(f1$par[, "sigma2"] > 0))
  expect_true(all(f1$S > 0))
  expect_true(is.na(f1$acc[["alpha"]]))
  expect_error(bsgs_en(Y, X, W, niter = 10, burn = 10, verbose = 0))
  expect_message(bsgs_en(Y, X, W, sdm = FALSE, alpha_fixed = 2, niter = 20, burn = 5, verbose = 10), "iteration 10 / 20")
})

test_that("the stability index can be sampled", {
  W <- rook_W(3); set.seed(1)
  X <- cbind(x1 = rnorm(9)); Y <- matrix(rnorm(9 * 4), 9, 4)
  set.seed(3)
  f <- expect_silent(bsgs_en(Y, X, W, sdm = FALSE, en = FALSE, niter = 40, burn = 10, verbose = 0))
  expect_true(all(f$par[, "alpha"] > 0.3 & f$par[, "alpha"] < 1.98))
  expect_identical(colnames(f$par), c("beta1", "mu", "rho", "sigma2", "alpha"))
})

test_that("the Poisson model, summaries, WAIC and R-hat work on the Mayotte data", {
  d <- mayotte$data
  E <- d$population * sum(d$dengue) / sum(d$population)
  X <- scale(as.matrix(d[, c("log_density", "rain_days")]))
  run <- function(seed) { set.seed(seed)
    bsgs_en(matrix(0, nrow(d), 1), X, mayotte$W, sdm = FALSE, pois = list(y = d$dengue, E = E),
            alpha_fixed = 1.6, niter = 300, burn = 100, verbose = 0) }
  f <- run(1); g <- run(2)
  expect_equal(dim(f$eta), c(200L, 17L))
  # posterior relative risks follow the standardised incidence ratios
  expect_gt(cor(colMeans(exp(f$eta)), d$dengue / E), 0.95)
  s <- summ(f, colnames(X))
  expect_identical(names(s), c("mean", "sd", "q025", "q975", "P_pos", "CI_excludes_0"))
  expect_identical(rownames(s), c("log_density", "rain_days", "mu", "rho", "sigma2", "alpha"))
  expect_true(all(s$CI_excludes_0 %in% c(0, 1)))
  w <- waic_pois(f, d$dengue, E)
  expect_named(w, c("WAIC", "p_WAIC")); expect_true(all(is.finite(w))); expect_gt(w[["p_WAIC"]], 0)
  r <- rhat(list(f$par, g$par))
  expect_named(r, colnames(f$par))
  expect_true(is.na(r[["alpha"]]))                    # alpha is fixed
  expect_true(all(r[c("beta1", "beta2", "rho")] > 0.9))
  expect_equal(unname(rhat(list(f$par, f$par))["rho"]), sqrt((200 - 1) / 200))
  eff <- spatial_effects(colMeans(f$par[, c("beta1", "beta2")]), numeric(0), mean(f$par[, "rho"]), mayotte$W, colnames(X))
  expect_equal(dim(eff), c(3L, 2L))
})
