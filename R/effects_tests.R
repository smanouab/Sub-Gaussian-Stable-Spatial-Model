## Direct, indirect and total effects; likelihood ratio tests

#' Direct, Indirect and Total Effects
#'
#' In a model with a spatial lag of the response, a change in a covariate
#' of one unit affects the response of all units. For the covariate
#' \eqn{k} the matrix of marginal effects is
#' \eqn{(I - \rho W)^{-1}(\beta_k I + \gamma_k W)}{(I - rho W)^(-1) (beta_k I + gamma_k W)}.
#' The direct effect is the mean of its diagonal, the total effect the
#' mean of its row sums, and the indirect (spillover) effect their
#' difference. The effects depend on the spatial parameters through
#' \eqn{\rho}{rho} only.
#'
#' \code{effects_sgs} takes a list of parameters, such as the component
#' \code{th} of a fit; \code{spatial_effects} takes the parameters
#' separately, which is convenient with posterior means from
#' \code{\link{bsgs_en}}.
#'
#' @param th List with components \code{beta}, \code{gamma} (possibly of
#'   length 0) and \code{rho}.
#' @param beta Coefficients of the covariates.
#' @param gamma Coefficients of the spatially lagged covariates;
#'   \code{numeric(0)} if there are none.
#' @param rho Spatial autoregressive parameter.
#' @param W Spatial weight matrix.
#' @param names Names of the covariates.
#'
#' @return A matrix with rows \code{direct}, \code{indirect} and
#'   \code{total} and one column per covariate.
#'
#' @seealso \code{\link{effects_se}}
#' @examples
#' W <- rook_W(4)
#' th <- list(beta = c(1, -0.5), gamma = c(0.6, -0.4), rho = 0.5)
#' effects_sgs(th, W, c("x1", "x2"))
#' spatial_effects(c(1, -0.5), numeric(0), 0.5, W)
#' @export
effects_sgs <- function(th, W, names = NULL) {
  n <- nrow(W); Ainv <- solve(diag(n) - th$rho * W); g <- if (length(th$gamma)) th$gamma else 0 * th$beta
  out <- sapply(seq_along(th$beta), function(k) { M <- Ainv %*% (th$beta[k] * diag(n) + g[k] * W)
    d <- mean(diag(M)); tt <- mean(rowSums(M)); c(direct = d, indirect = tt - d, total = tt) })
  colnames(out) <- if (is.null(names)) paste0("x", seq_along(th$beta)) else names; out
}

#' @rdname effects_sgs
#' @export
spatial_effects <- function(beta, gamma, rho, W, names = NULL) {
  n <- nrow(W); Ainv <- solve(diag(n) - rho * W)
  if (!length(gamma)) gamma <- rep(0, length(beta))
  out <- sapply(seq_along(beta), function(k) { Sk <- Ainv %*% (diag(n) * beta[k] + W * gamma[k])
    d <- mean(diag(Sk)); tt <- mean(rowSums(Sk)); c(direct = d, indirect = tt - d, total = tt) })
  colnames(out) <- if (is.null(names)) paste0("x", seq_along(beta)) else names; out
}

#' Standard Errors of the Direct, Indirect and Total Effects
#'
#' Applies the delta method to the effects of \code{\link{effects_sgs}},
#' with a numerical Jacobian and the covariance matrix of the estimates
#' stored in the fit.
#'
#' @param fit A fit returned by \code{\link{fit_model}} with
#'   \code{se = TRUE}.
#' @param W Spatial weight matrix used for the fit.
#' @param names Names of the covariates.
#'
#' @return A data frame with one row per effect and covariate, and columns
#'   \code{effect}, \code{covariate}, \code{est}, \code{se} and \code{z}.
#'   The standard error of an indirect effect that is identically zero
#'   (no spatial lag of the response and no lagged covariates) is
#'   \code{NA}.
#'
#' @seealso \code{\link{effects_sgs}}, \code{\link{std_errors}}
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 8, seed = 1)
#' ctrl <- sgs_control(K_em = 300, K_lik = 1000, K_se = 2000,
#'                     min_iter = 20, max_iter = 25)
#' fit <- fit_model(s$dat, "SAR", seed = 1, control = ctrl)
#' effects_se(fit, s$dat$W)
#' @export
effects_se <- function(fit, W, names = fit$xnames) {
  if (is.null(fit$vcov)) stop("The fit has no covariance matrix: use fit_model(..., se = TRUE).")
  spec <- fit$spec; p <- length(fit$th$beta); tfe <- isTRUE(fit$tfe)
  if (is.null(names)) names <- paste0("x", seq_len(p))
  x0 <- pack_th(fit$th, spec, tfe)
  g <- function(v) as.vector(effects_sgs(unpack_th(v, p, spec, tfe), W, names))
  e0 <- g(x0); h <- 1e-5 * (abs(x0) + 0.1)
  J <- sapply(seq_along(x0), function(r) { a <- b <- x0; a[r] <- a[r] + h[r]; b[r] <- b[r] - h[r]; (g(a) - g(b)) / (2 * h[r]) })
  se <- sqrt(pmax(0, rowSums((J %*% fit$vcov) * J)))
  out <- data.frame(effect = rep(c("direct", "indirect", "total"), length(names)),
                    covariate = rep(names, each = 3), est = e0, se = se, z = e0 / se)
  out$se[out$effect == "indirect" & abs(out$est) < 1e-12] <- NA; out
}

#' Likelihood Ratio Tests
#'
#' \code{lr_test} compares two nested specifications fitted to the same
#' data, with the simulated log-likelihoods of the sub-Gaussian stable
#' models; the statistic is compared with a chi-squared distribution whose
#' degrees of freedom are the difference in the numbers of parameters.
#' For the comparison to be meaningful, both models should be fitted with
#' the same \code{seed} and the same numbers of draws.
#'
#' \code{test_gaussian} tests the Gaussian model
#' (\eqn{\alpha = 2}{alpha = 2}) against the sub-Gaussian stable model.
#' Since \eqn{\alpha = 2}{alpha = 2} is on the boundary of the parameter
#' space, the statistic is compared with an equal mixture of a point mass
#' at zero and a chi-squared distribution with one degree of freedom,
#' whose 95\% quantile is 2.71.
#'
#' @param fit0,fit1 Fits returned by \code{\link{fit_model}}, of the
#'   restricted and of the larger specification.
#' @param fit A fit returned by \code{\link{fit_model}}.
#' @param level Level of the test.
#'
#' @return \code{lr_test} returns a data frame with columns \code{H0},
#'   \code{H1}, \code{LR}, \code{df} and \code{p}; \code{test_gaussian} a
#'   data frame with columns \code{LR}, \code{critical}, \code{p} and
#'   \code{reject}.
#'
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 8, seed = 1)
#' ctrl <- sgs_control(K_em = 300, K_lik = 1000, min_iter = 20, max_iter = 25)
#' f0 <- fit_model(s$dat, "SAR", seed = 1, se = FALSE, control = ctrl)
#' f1 <- fit_model(s$dat, "SDM", seed = 1, se = FALSE, control = ctrl)
#' lr_test(f0, f1)
#' test_gaussian(f0)
#' @export
lr_test <- function(fit0, fit1) {
  s <- 2 * (fit1$ll - fit0$ll); df <- fit1$npar - fit0$npar
  if (!all(fit0$spec <= fit1$spec) || df <= 0) {
    stop("The specification of fit0 must be nested in that of fit1, with fewer parameters.")
  }
  data.frame(H0 = fit0$name, H1 = fit1$name, LR = s, df = df,
             p = stats::pchisq(s, df, lower.tail = FALSE))
}

#' @rdname lr_test
#' @export
test_gaussian <- function(fit, level = 0.05) {
  LR <- fit$LR; crit <- stats::qchisq(1 - 2 * level, 1)
  data.frame(LR = LR, critical = crit,
             p = if (LR > 0) 0.5 * stats::pchisq(LR, 1, lower.tail = FALSE) else 1,
             reject = LR > crit)
}
