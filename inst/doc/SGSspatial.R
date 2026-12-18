## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>",
                      fig.width = 7, fig.height = 4)

## -----------------------------------------------------------------------------
library(SGSspatial)

## -----------------------------------------------------------------------------
t(sapply(SPECS, identity))

## ----simulate-----------------------------------------------------------------
s <- sim_panel("SDM", alpha = 1.5, k = 5, m = 16, seed = 2026)
dim(s$dat$Y)
s$truth

## ----fit----------------------------------------------------------------------
ctrl <- sgs_control(K_em = 500, K_lik = 4000, K_se = 20000,
                    min_iter = 20, max_iter = 60)
fits <- lapply(c(SAR = "SAR", SDM = "SDM", GNS = "GNS"), function(name)
  fit_model(s$dat, name, seed = 1, control = ctrl))
round(summary_table(fits), 3)

## ----estimates----------------------------------------------------------------
round(fits$SDM$se, 3)

## ----tests--------------------------------------------------------------------
lr_test(fits$SAR, fits$SDM)
lr_test(fits$SDM, fits$GNS)

## ----gaussian-----------------------------------------------------------------
test_gaussian(fits$SDM)

## ----effects------------------------------------------------------------------
effects_se(fits$SDM, s$dat$W)

## ----mixing-------------------------------------------------------------------
plot(s$S, fits$SDM$postS[, "S_med"], log = "xy",
     xlab = "Simulated mixing variable", ylab = "Posterior median")
abline(0, 1, lty = 2)

## ----covid--------------------------------------------------------------------
d <- covid_panels$Europe
dat <- make_data(d$Y, d$X, d$W, tfe = TRUE)
c(countries = dat$n, months = dat$m)

fits_eu <- lapply(c(SAR = "SAR", SEM = "SEM", SDM = "SDM"), function(name)
  fit_model(dat, name, seed = 1, control = ctrl))
round(summary_table(fits_eu)[, c("rho", "lambda", "alpha", "LR",
                                 "AIC_SGS", "AIC_Gauss")], 3)
round(fits_eu$SAR$se, 3)

## ----covid-mixing-------------------------------------------------------------
S_med <- fits_eu$SAR$postS[, "S_med"]
plot(S_med, type = "b", pch = 19, xaxt = "n", xlab = "",
     ylab = "Posterior median of the mixing variable")
axis(1, at = seq(1, 24, by = 3), labels = d$periods[seq(1, 24, by = 3)])
abline(h = 1, lty = 3)

## ----mayotte------------------------------------------------------------------
m <- mayotte$data
E <- m$population * sum(m$dengue) / sum(m$population)
X <- scale(as.matrix(m[, mayotte$covariates$dengue]))

run <- function(alpha, seed) {
  set.seed(seed)
  bsgs_en(matrix(0, nrow(m), 1), X, mayotte$W, sdm = FALSE,
          pois = list(y = m$dengue, E = E), alpha_fixed = alpha,
          niter = 4000, burn = 1000, thin = 5, verbose = 0)
}
chains <- lapply(1:2, function(seed) run(1.6, seed))
round(rhat(lapply(chains, function(f) f$par)), 3)
summ(chains[[1]], colnames(X))

## ----risks--------------------------------------------------------------------
eta <- do.call(rbind, lapply(chains, function(f) f$eta))
data.frame(commune = m$commune, cases = m$dengue, expected = round(E, 1),
           RR = round(colMeans(exp(eta)), 2),
           P_excess = round(colMeans(eta > 0), 2))

## ----alpha--------------------------------------------------------------------
alt <- lapply(c("1.2" = 1.2, "1.6" = 1.6, "2" = 2), run, seed = 11)
sapply(alt, function(f) c(waic_pois(f, m$dengue, E),
                          high_risk = sum(colMeans(f$eta > 0) > 0.8)))

