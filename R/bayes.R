## Bayesian SGS-SAR / SGS-SDM sampler with Elastic-Net prior,
## summaries, WAIC and R-hat

logdetM <- function(par, W)
  as.numeric(determinant(diag(nrow(W)) - par * W, logarithm = TRUE)$modulus)
rinvgauss <- function(n, mu, lambda) {
  nu <- rnorm(n); y <- nu^2
  x  <- mu + mu^2 * y / (2 * lambda) - mu / (2 * lambda) * sqrt(4 * mu * lambda * y + mu^2 * y^2)
  ifelse(runif(n) <= mu / (mu + x), x, mu^2 / x)
}

#' Bayesian Sub-Gaussian Stable Spatial Model with Elastic Net Prior
#'
#' Metropolis-within-Gibbs sampler for the spatial autoregressive (SAR)
#' and spatial Durbin (SDM) models with sub-Gaussian
#' \eqn{\alpha}{alpha}-stable errors,
#' \deqn{y_j = \rho W y_j + X \beta + W X \gamma + \mu 1 +
#'   \sqrt{S_j}\,\varepsilon_j, \qquad \varepsilon_j \sim N(0, \sigma^2 I_n),}{y_j = rho W y_j + X beta + W X gamma + mu 1 + sqrt(S_j) eps_j,   eps_j ~ N(0, sigma^2 I_n),}
#' where the \eqn{S_j} are positive stable variables with index
#' \eqn{\alpha/2}{alpha/2}. For count data (argument \code{pois}), the
#' counts \eqn{y_i} are Poisson with mean \eqn{E_i \exp(\eta_i)}{E_i
#' exp(eta_i)} and the model above applies to the vector of latent log
#' relative risks \eqn{\eta}{eta} (one replication).
#'
#' With \code{en = TRUE} the regression coefficients have an Elastic Net
#' prior, written as a scale mixture of normal distributions, with
#' separate penalties for the group of direct coefficients
#' \eqn{\beta}{beta} and for the group of spillover coefficients
#' \eqn{\gamma}{gamma}; the penalties have gamma priors and are sampled.
#' With \code{en = FALSE} the coefficients have independent normal priors
#' with variance \code{v_flat}.
#'
#' At each iteration the sampler updates the latent log relative risks
#' (random-walk Metropolis, count data only), the mixing variables
#' (independence Metropolis with \code{n_try} proposals from their prior),
#' the coefficients and the intercept (Gibbs), the Elastic Net mixing
#' variables and penalties, \eqn{\rho}{rho} (random-walk Metropolis on
#' \eqn{(-0.99, 0.99)}), \eqn{\sigma^2}{sigma^2} (Gibbs) and, unless it is
#' fixed, \eqn{\alpha}{alpha} (random-walk Metropolis on
#' \eqn{(0.3, 1.98)}). The scales of the random walks are adapted during
#' the burn-in.
#'
#' With a single replication, as in disease mapping, the data carry very
#' little information about \eqn{\alpha}{alpha}: it is then advisable to
#' fix it with \code{alpha_fixed} and to compare several values.
#'
#' @param Y Numeric matrix of the response, with \eqn{n} rows (spatial
#'   units) and \eqn{m} columns (replications). Ignored if \code{pois} is
#'   supplied, in which case only its number of rows matters.
#' @param X \eqn{n \times p}{n x p} matrix of covariates, without an
#'   intercept column.
#' @param W Row-standardised spatial weight matrix.
#' @param sdm Logical: spatial Durbin model (with \eqn{WX}, default) or
#'   spatial autoregressive model.
#' @param en Logical: Elastic Net prior (default) or normal prior.
#' @param pois For count data, a list with components \code{y} (observed
#'   counts) and \code{E} (expected counts); \code{NULL} for a continuous
#'   response.
#' @param niter Number of iterations.
#' @param burn Number of burn-in iterations.
#' @param thin Thinning interval.
#' @param n_try Number of Metropolis proposals for the mixing variables
#'   at each iteration.
#' @param alpha_every \eqn{\alpha}{alpha} is updated every
#'   \code{alpha_every} iterations.
#' @param alpha_fixed Value at which \eqn{\alpha}{alpha} is fixed;
#'   \code{NULL} to sample it.
#' @param alpha0 Starting value of \eqn{\alpha}{alpha} when it is
#'   sampled.
#' @param hyper Named list of hyperparameters that replace the defaults:
#'   \code{a1}, \code{b1} (gamma prior of the squared lasso penalty),
#'   \code{a2}, \code{b2} (gamma prior of the ridge penalty), \code{a_s},
#'   \code{b_s} (inverse gamma prior of \eqn{\sigma^2}{sigma^2}),
#'   \code{v_flat} (prior variance of the coefficients when
#'   \code{en = FALSE}) and \code{v_mu} (prior variance of the
#'   intercept). The defaults are 1, 0.1, 1, 1, 0.1, 0.1, 100 and 100.
#' @param verbose A progress message is printed every \code{verbose}
#'   iterations; 0 for no message.
#'
#' @return A list with components
#'   \item{par}{matrix of posterior draws, with columns \code{beta1},
#'     ..., \code{gamma1}, ... (if \code{sdm}), \code{mu}, \code{rho},
#'     \code{sigma2} and \code{alpha};}
#'   \item{hyp}{matrix of draws of the squared lasso penalties
#'     (\code{l1sq_g1}, ...) and of the ridge penalties (\code{l2_g1},
#'     ...) of each group of coefficients;}
#'   \item{S}{matrix of draws of the mixing variables;}
#'   \item{eta}{matrix of draws of the latent log relative risks (count
#'     data), otherwise \code{NULL};}
#'   \item{acc}{acceptance rates of \eqn{\rho}{rho} and
#'     \eqn{\alpha}{alpha} after the burn-in;}
#'   \item{sdm, p}{the type of model and the number of covariates.}
#'
#' @references Manou-Abi, S. M., Atchade, N., Ayecoro, M. C. and Kpatinvo,
#'   P. (2026). Sub-Gaussian stable spatial modelling: general nesting
#'   structures, EM estimation and regularization. Preprint.
#' @seealso \code{\link{summ}}, \code{\link{waic_pois}},
#'   \code{\link{rhat}}, \code{\link{spatial_effects}},
#'   \code{\link{mayotte}}
#' @examples
#' # Dengue counts in the 17 communes of Mayotte
#' d <- mayotte$data
#' E <- d$population * sum(d$dengue) / sum(d$population)
#' X <- scale(as.matrix(d[, c("log_density", "rain_days")]))
#' set.seed(1)
#' fit <- bsgs_en(matrix(0, nrow(d), 1), X, mayotte$W, sdm = FALSE,
#'                pois = list(y = d$dengue, E = E), alpha_fixed = 1.6,
#'                niter = 600, burn = 200, verbose = 0)
#' summ(fit, colnames(X))
#' waic_pois(fit, d$dengue, E)
#' # posterior mean of the relative risks
#' round(setNames(colMeans(exp(fit$eta)), d$commune), 2)
#' @export
bsgs_en <- function(Y, X, W, sdm = TRUE, en = TRUE, pois = NULL,
                    niter = 3000, burn = 1000, thin = 1, n_try = 10, alpha_every = 2,
                    alpha_fixed = NULL, alpha0 = 1.5, hyper = list(), verbose = 500) {
  h <- modifyList(list(a1 = 1, b1 = 0.1, a2 = 1, b2 = 1, a_s = 0.1, b_s = 0.1, v_flat = 100, v_mu = 100), hyper)
  if (burn >= niter) stop("burn must be smaller than niter.")
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  if (!is.null(pois)) Y <- matrix(log((pois$y + 0.5) / pois$E), n, 1)
  m  <- ncol(Y)
  Xd <- if (sdm) cbind(X, W %*% X) else X
  qd <- ncol(Xd)
  grp <- if (sdm) list(1:p, p + 1:p) else list(1:p)
  ng  <- length(grp)
  Zr  <- cbind(Xd, 1); ZtZ <- crossprod(Zr)
  coef <- rep(0, qd); mu <- 0; rho <- 0; sigma2 <- 1
  alpha <- if (is.null(alpha_fixed)) alpha0 else alpha_fixed
  S <- rep(1, m)
  zl <- lapply(grp, function(g) rep(1, length(g)))
  delta <- rep(1, ng); lam2 <- rep(1, ng)
  s_rho <- 0.05; s_alpha <- 0.1; s_l2 <- 0.4; s_eta <- 0.3
  keep <- seq(burn + 1, niter, by = thin)
  cn <- c(paste0("beta", 1:p), if (sdm) paste0("gamma", 1:p), "mu", "rho", "sigma2", "alpha")
  par_out <- matrix(NA_real_, length(keep), qd + 3 + 1, dimnames = list(NULL, cn))
  hyp_out <- matrix(NA_real_, length(keep), 2 * ng, dimnames = list(NULL, c(paste0("l1sq_g", 1:ng), paste0("l2_g", 1:ng))))
  S_out   <- matrix(NA_real_, length(keep), m)
  eta_out <- if (!is.null(pois)) matrix(NA_real_, length(keep), n) else NULL
  acc_rho <- 0; acc_alpha <- 0; n_alpha <- 0; ik <- 0
  for (it in seq_len(niter)) {
    A  <- diag(n) - rho * W
    xb <- as.numeric(Xd %*% coef)
    if (!is.null(pois)) {
      R <- as.numeric(A %*% Y[, 1]) - xb - mu
      v <- 1 / (2 * S[1] * sigma2); acc_e <- 0
      for (i in 1:n) {
        d  <- rnorm(1, 0, s_eta); Ai <- A[, i]
        dq <- 2 * d * sum(R * Ai) + d^2 * sum(Ai^2)
        lr <- pois$y[i] * d - pois$E[i] * (exp(Y[i, 1] + d) - exp(Y[i, 1])) - v * dq
        if (log(runif(1)) < lr) { Y[i, 1] <- Y[i, 1] + d; R <- R + Ai * d; acc_e <- acc_e + 1 }
      }
      if (it <= burn) s_eta <- s_eta * exp((acc_e / n - 0.35) / sqrt(it))
    }
    AY <- A %*% Y
    R  <- AY - xb - mu
    q  <- colSums(R^2)
    for (tr in seq_len(n_try)) {
      Sp   <- rps(m, alpha / 2)
      logr <- -(n / 2) * (log(Sp) - log(S)) - q / (2 * sigma2) * (1 / Sp - 1 / S)
      logr[!is.finite(Sp) | Sp <= 0] <- -Inf
      ok <- log(runif(m)) < logr
      S[ok] <- Sp[ok]
    }
    w <- 1 / (S * sigma2)
    pp <- numeric(qd)
    for (g in seq_len(ng)) pp[grp[[g]]] <- if (en) 1 / zl[[g]] + lam2[g] else 1 / h$v_flat
    Prec <- ZtZ * sum(w) + diag(c(pp, 1 / h$v_mu))
    rhs  <- crossprod(Zr, as.numeric(AY %*% w))
    L    <- chol(Prec)
    draw <- as.numeric(chol2inv(L) %*% rhs + backsolve(L, rnorm(qd + 1)))
    coef <- draw[1:qd]; mu <- draw[qd + 1]
    xb   <- as.numeric(Xd %*% coef)
    if (en) for (g in seq_len(ng)) {
      b <- coef[grp[[g]]]; pg <- length(b); zc <- zl[[g]]
      mu_ig <- pmin(sqrt(delta[g]) / pmax(abs(b), 1e-8), 1e8)
      zp <- 1 / rinvgauss(pg, mu_ig, delta[g])
      ok <- is.finite(zp) & zp > 0
      lr <- 0.5 * (log1p(lam2[g] * zp) - log1p(lam2[g] * zc))
      acc <- ok & (log(runif(pg)) < lr)
      zc[acc] <- zp[acc]; zl[[g]] <- zc
      delta[g] <- rgamma(1, h$a1 + pg, rate = h$b1 + sum(zc) / 2)
      sb2 <- sum(b^2)
      lp  <- function(ph) { l2 <- exp(ph); sum(0.5 * log(1 / zc + l2)) - l2 * sb2 / 2 + h$a2 * ph - h$b2 * l2 }
      php <- log(lam2[g]) + rnorm(1, 0, s_l2)
      if (log(runif(1)) < lp(php) - lp(log(lam2[g]))) lam2[g] <- exp(php)
    }
    WY  <- W %*% Y
    lpr <- function(r) m * logdetM(r, W) - sum(w * colSums(((Y - r * WY) - xb - mu)^2)) / 2
    rp  <- rho + rnorm(1, 0, s_rho); a_r <- 0
    if (abs(rp) < 0.99 && log(runif(1)) < lpr(rp) - lpr(rho)) { rho <- rp; a_r <- 1 }
    if (it <= burn) s_rho <- s_rho * exp((a_r - 0.3) / sqrt(it)) else acc_rho <- acc_rho + a_r
    q <- colSums(((Y - rho * WY) - xb - mu)^2)
    sigma2 <- 1 / rgamma(1, h$a_s + n * m / 2, rate = h$b_s + 0.5 * sum(q / S))
    if (is.null(alpha_fixed) && it %% alpha_every == 0) {
      ap <- alpha + rnorm(1, 0, s_alpha); a_a <- 0
      if (ap > 0.3 && ap < 1.98 &&
          log(runif(1)) < sum(ld_safe(S, ap / 2)) - sum(ld_safe(S, alpha / 2))) { alpha <- ap; a_a <- 1 }
      if (it <= burn) s_alpha <- s_alpha * exp((a_a - 0.3) / sqrt(it)) else
        { acc_alpha <- acc_alpha + a_a; n_alpha <- n_alpha + 1 }
    }
    if (it %in% keep) {
      ik <- ik + 1
      par_out[ik, ] <- c(coef, mu, rho, sigma2, alpha)
      hyp_out[ik, ] <- c(delta, lam2)
      S_out[ik, ]   <- S
      if (!is.null(pois)) eta_out[ik, ] <- Y[, 1]
    }
    if (verbose > 0 && it %% verbose == 0)
      message(sprintf("iteration %d / %d | rho = %.3f | sigma2 = %.3f | alpha = %.3f", it, niter, rho, sigma2, alpha))
  }
  list(par = par_out, hyp = hyp_out, S = S_out, eta = eta_out,
       acc = c(rho = acc_rho / max(1, niter - burn), alpha = if (n_alpha > 0) acc_alpha / n_alpha else NA),
       sdm = sdm, p = p)
}

#' Posterior Summary of a Bayesian Fit
#'
#' Summarises the posterior draws of the parameters of a fit returned by
#' \code{\link{bsgs_en}}.
#'
#' @param fit A fit returned by \code{\link{bsgs_en}}.
#' @param labels Optional names for the first rows of the table (for
#'   instance the names of the covariates).
#'
#' @return A data frame with one row per parameter and columns
#'   \code{mean}, \code{sd}, \code{q025}, \code{q975} (posterior mean,
#'   standard deviation and 2.5\% and 97.5\% quantiles), \code{P_pos}
#'   (posterior probability that the parameter is positive) and
#'   \code{CI_excludes_0} (1 if the 95\% credible interval excludes zero,
#'   0 otherwise). The values are rounded to three decimals.
#'
#' @seealso \code{\link{bsgs_en}}
#' @examples
#' W <- rook_W(4)
#' set.seed(1)
#' X <- cbind(x1 = rnorm(16), x2 = rnorm(16))
#' Y <- matrix(as.numeric(solve(diag(16) - 0.4 * W, X %*% c(1, -0.5) + rnorm(16))), 16, 1)
#' fit <- bsgs_en(Y, X, W, sdm = FALSE, alpha_fixed = 1.8,
#'                niter = 400, burn = 100, verbose = 0)
#' summ(fit, colnames(X))
#' @export
summ <- function(fit, labels = NULL) {
  M <- fit$par
  out <- data.frame(mean = colMeans(M), sd = apply(M, 2, sd),
                    q025 = apply(M, 2, quantile, 0.025), q975 = apply(M, 2, quantile, 0.975))
  out$P_pos <- colMeans(M > 0)
  out$CI_excludes_0 <- out$q025 > 0 | out$q975 < 0
  out <- round(out, 3)
  if (!is.null(labels)) rownames(out)[seq_along(labels)] <- labels
  out
}

#' WAIC of a Poisson Fit and Potential Scale Reduction Factor
#'
#' \code{waic_pois} computes the widely applicable information criterion
#' of a fit of \code{\link{bsgs_en}} to count data, from the Poisson
#' likelihood of the counts given the latent log relative risks.
#' \code{rhat} computes the potential scale reduction factor of Gelman and
#' Rubin for each parameter, from several chains run with different
#' seeds.
#'
#' @param fit A fit returned by \code{\link{bsgs_en}} with the argument
#'   \code{pois}.
#' @param y Observed counts.
#' @param E Expected counts.
#' @param chains List of matrices of posterior draws (draws in rows,
#'   parameters in named columns), one per chain, with the same
#'   dimensions; for instance the components \code{par} of several fits.
#'
#' @return \code{waic_pois} returns a vector with elements \code{WAIC} and
#'   \code{p_WAIC} (effective number of parameters). \code{rhat} returns a
#'   named vector with one value per parameter, \code{NA} for a parameter
#'   that does not vary.
#'
#' @seealso \code{\link{bsgs_en}}
#' @examples
#' d <- mayotte$data
#' E <- d$population * sum(d$dengue) / sum(d$population)
#' X <- scale(as.matrix(d[, "log_density", drop = FALSE]))
#' run <- function(seed) {
#'   set.seed(seed)
#'   bsgs_en(matrix(0, nrow(d), 1), X, mayotte$W, sdm = FALSE,
#'           pois = list(y = d$dengue, E = E), alpha_fixed = 1.6,
#'           niter = 400, burn = 200, verbose = 0)
#' }
#' fits <- lapply(1:2, run)
#' waic_pois(fits[[1]], d$dengue, E)
#' round(rhat(lapply(fits, function(f) f$par)), 2)
#' @export
waic_pois <- function(fit, y, E) {
  ll <- sapply(seq_along(y), function(i) dpois(y[i], E[i] * exp(fit$eta[, i]), log = TRUE))
  lppd <- sum(log(colMeans(exp(ll)))); pw <- sum(apply(ll, 2, var))
  c(WAIC = -2 * (lppd - pw), p_WAIC = pw)
}

#' @rdname waic_pois
#' @export
rhat <- function(chains) {             # list of matrices (draws x parameters)
  L <- nrow(chains[[1]]); J <- length(chains)
  sapply(colnames(chains[[1]]), function(v) {
    x <- sapply(chains, function(M) M[, v]); if (sd(as.vector(x)) < 1e-12) return(NA)
    Wv <- mean(apply(x, 2, var)); Bv <- L * var(colMeans(x))
    sqrt(((L - 1) / L * Wv + Bv / L) / Wv) })
}
