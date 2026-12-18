## Sub-Gaussian stable (SGS) spatial models for replicated or panel data
##   - E-step by importance sampling, steps CM-1 to CM-5
##   - replication-specific effects: Lee and Yu transformation, n -> n - 1,
##     centred residuals, log-determinants minus log(1 - rho) and
##     log(1 - lambda)
##   - several starting points when both rho and lambda are present

#' Spatial Model Specifications
#'
#' The six specifications nested in the general nesting spatial (GNS)
#' model. Each element is a named logical vector with components
#' \code{durbin} (spatially lagged covariates \eqn{WX}), \code{use_rho}
#' (spatial lag of the response) and \code{use_lambda} (spatial lag of
#' the errors).
#'
#' \tabular{llll}{
#'   Name \tab \code{durbin} \tab \code{use_rho} \tab \code{use_lambda} \cr
#'   \code{SAR}  \tab no  \tab yes \tab no  \cr
#'   \code{SEM}  \tab no  \tab no  \tab yes \cr
#'   \code{SDM}  \tab yes \tab yes \tab no  \cr
#'   \code{SDEM} \tab yes \tab no  \tab yes \cr
#'   \code{SAC}  \tab no  \tab yes \tab yes \cr
#'   \code{GNS}  \tab yes \tab yes \tab yes
#' }
#'
#' @format A named list of six logical vectors of length 3.
#' @seealso \code{\link{fit_model}}
#' @examples
#' names(SPECS)
#' SPECS$SDM
#' @export
SPECS <- list(SAR  = c(durbin = FALSE, use_rho = TRUE,  use_lambda = FALSE),
              SEM  = c(durbin = FALSE, use_rho = FALSE, use_lambda = TRUE),
              SDM  = c(durbin = TRUE,  use_rho = TRUE,  use_lambda = FALSE),
              SDEM = c(durbin = TRUE,  use_rho = FALSE, use_lambda = TRUE),
              SAC  = c(durbin = FALSE, use_rho = TRUE,  use_lambda = TRUE),
              GNS  = c(durbin = TRUE,  use_rho = TRUE,  use_lambda = TRUE))

#' Tuning Constants of the Monte Carlo ECM Algorithm
#'
#' Collects the constants used by \code{\link{fit_model}},
#' \code{\link{em_fit}} and \code{\link{refine_fit}}. The defaults are the
#' values used in the reference paper; smaller numbers of draws and
#' iterations make the functions faster and less accurate.
#'
#' @param K_em Number of draws of the mixing variable in the E-step. If
#'   \code{NULL} (default) it depends on the number of spatial units
#'   \eqn{n}: 2000 if \eqn{n \le 40}{n <= 40}, 5000 if
#'   \eqn{n \le 150}{n <= 150} and 10000 otherwise.
#' @param K_lik Number of fixed draws used in the final step and in the
#'   simulated likelihood.
#' @param K_se Number of fixed draws used for the numerical Hessian that
#'   gives the standard errors. A small number of draws overestimates the
#'   curvature in \eqn{\alpha}{alpha}.
#' @param min_iter,max_iter Minimal and maximal numbers of iterations of
#'   the algorithm; \code{min_iter} must be at least 20.
#' @param tol Tolerance of the stopping rule: the algorithm stops when the
#'   means of the last 10 iterates and of the 10 iterates before them
#'   differ by less than \code{tol} for every parameter.
#' @param alpha_min,alpha_max Bounds of \eqn{\alpha}{alpha} in step CM-5;
#'   they must lie within the range of the table of log-densities.
#' @param alpha_ref Upper bound of \eqn{\alpha}{alpha} in the final step.
#'
#' @return A list with the components above.
#'
#' @examples
#' str(sgs_control())
#' # faster, less accurate settings
#' ctrl <- sgs_control(K_em = 500, K_lik = 2000, K_se = 5000,
#'                     min_iter = 20, max_iter = 40)
#' @export
sgs_control <- function(K_em = NULL, K_lik = 20000, K_se = 200000,
                        min_iter = 40, max_iter = 200, tol = 5e-3,
                        alpha_min = 0.30, alpha_max = 1.98, alpha_ref = 1.998) {
  pos <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!is.null(K_em) && !pos(K_em)) stop("K_em must be NULL or a positive number.")
  if (!pos(K_lik) || !pos(K_se)) stop("K_lik and K_se must be positive numbers.")
  if (!pos(min_iter) || !pos(max_iter) || min_iter < 20 || max_iter < min_iter) {
    stop("min_iter must be at least 20 and max_iter at least min_iter.")
  }
  if (!pos(tol)) stop("tol must be a positive number.")
  if (!pos(alpha_min) || !pos(alpha_max) || !pos(alpha_ref) ||
      alpha_min >= alpha_max || alpha_max > alpha_ref || alpha_ref >= 2) {
    stop("0 < alpha_min < alpha_max <= alpha_ref < 2 is required.")
  }
  list(K_em = K_em, K_lik = K_lik, K_se = K_se, min_iter = min_iter,
       max_iter = max_iter, tol = tol, alpha_min = alpha_min,
       alpha_max = alpha_max, alpha_ref = alpha_ref)
}

K_EM <- function(n) if (n <= 40) 2000 else if (n <= 150) 5000 else 10000

## Importance weights pi_jk, n_eff = n or n - 1
post_w <- function(q, sigma2, Sk, neff) {
  lw <- -(neff / 2) * matrix(log(Sk), length(q), length(Sk), byrow = TRUE) - tcrossprod(q, 1 / Sk) / (2 * sigma2)
  P  <- exp(lw - apply(lw, 1, max))
  P / rowSums(P)
}


## 1. Data and residuals

#' Prepare the Data of a Spatial Model
#'
#' Puts the response, the covariates and the spatial weight matrix in the
#' form used by the fitting functions, and computes the quantities that do
#' not depend on the parameters (eigenvalues of \eqn{W}, spatial lag of
#' the response, bounds of the spatial parameters).
#'
#' The \eqn{m} columns of \code{Y} are the replications of the spatial
#' process on the same \eqn{n} units: independent replications, or the
#' periods of a panel. With \code{tfe = TRUE} each replication has its own
#' intercept, which is eliminated by centring (transformation of Lee and
#' Yu): the effective number of units becomes \eqn{n - 1} and the
#' log-determinants are corrected by \eqn{-\log(1 - \rho)}{-log(1 - rho)}
#' and \eqn{-\log(1 - \lambda)}{-log(1 - lambda)}. With \code{tfe = FALSE}
#' the model has one intercept \eqn{\mu}{mu} common to all replications.
#'
#' @param Y Numeric matrix of the response, with \eqn{n} rows (spatial
#'   units) and \eqn{m} columns (replications or periods).
#' @param X Covariates: an \eqn{n \times p}{n x p} matrix if they are the
#'   same for all replications, or an \eqn{n \times p \times m}{n x p x m}
#'   array if they vary. Without an intercept column.
#' @param W Row-standardised \eqn{n \times n}{n x n} spatial weight
#'   matrix.
#' @param tfe Logical: replication-specific effects (default) or a common
#'   intercept.
#'
#' @return A list with components \code{Y}, \code{X} (as an array),
#'   \code{W}, \code{WY}, \code{ev} (real parts of the eigenvalues of
#'   \code{W}), \code{n}, \code{m}, \code{p}, \code{tfe}, \code{neff}
#'   (\eqn{n} or \eqn{n - 1}), \code{xnames} (names of the covariates) and
#'   \code{lo}, \code{hi} (bounds of \eqn{\rho}{rho} and
#'   \eqn{\lambda}{lambda}).
#'
#' @seealso \code{\link{fit_model}}, \code{\link{sim_panel}}
#' @examples
#' W <- rook_W(4)
#' set.seed(1)
#' X <- cbind(x1 = rnorm(16), x2 = rnorm(16))
#' Y <- matrix(rnorm(16 * 5), 16, 5)
#' dat <- make_data(Y, X, W, tfe = TRUE)
#' c(n = dat$n, m = dat$m, p = dat$p, neff = dat$neff)
#' c(dat$lo, dat$hi)
#' @export
make_data <- function(Y, X, W, tfe = TRUE) {
  Y <- as.matrix(Y); n <- nrow(Y); m <- ncol(Y)
  if (length(dim(X)) == 2) X <- array(X, c(dim(X), m), dimnames = list(NULL, colnames(X), NULL))
  stopifnot(dim(X)[1] == n, dim(X)[3] == m, nrow(W) == n, max(abs(rowSums(W) - 1)) < 1e-10)
  if (is.null(dimnames(X)[[2]])) dimnames(X) <- list(NULL, paste0("x", seq_len(dim(X)[2])), NULL)
  ev <- Re(eigen(W, only.values = TRUE)$values)
  list(Y = Y, X = X, W = W, WY = W %*% Y, ev = ev, n = n, m = m, p = dim(X)[2],
       tfe = tfe, neff = n - tfe, xnames = dimnames(X)[[2]],
       lo = 1 / min(ev) + 1e-3, hi = 1 - 1e-3)
}

#' Likelihood of a Sub-Gaussian Stable Spatial Model
#'
#' Functions that evaluate the model at given parameter values.
#' \code{XdL_of} builds the list of design matrices, one per replication
#' (\eqn{X_j}, or \eqn{(X_j, W X_j)} for a Durbin specification).
#' \code{resid_sgs} returns the residuals
#' \deqn{R_j = (I - \lambda W)\{(I - \rho W) y_j - X_j \beta - W X_j \gamma\} - \mu 1,}{R_j = (I - lambda W) ((I - rho W) y_j - X_j beta - W X_j gamma) - mu 1,}
#' centred within each replication when the data have
#' replication-specific effects. \code{ll_hat} is the simulated
#' log-likelihood of the sub-Gaussian stable model, in which the integral
#' over the positive stable mixing variable is replaced by an average over
#' the draws \code{rps_from(U0, V0, alpha/2)}; with fixed \code{U0} and
#' \code{V0} it is a smooth function of all the parameters. \code{ll_gauss}
#' is the exact log-likelihood of the Gaussian model
#' (\eqn{\alpha = 2}{alpha = 2}), to which \code{ll_hat} reduces when
#' \code{th$alpha >= 2}.
#'
#' @param dat Data prepared by \code{\link{make_data}}.
#' @param durbin Logical: include the spatially lagged covariates.
#' @param th List of parameters with components \code{beta}, \code{gamma}
#'   (\code{numeric(0)} without Durbin terms), \code{mu}, \code{rho},
#'   \code{lambda}, \code{sigma2} and \code{alpha}.
#' @param XdL List of design matrices returned by \code{XdL_of}.
#' @param U0,V0 Fixed uniform (on \eqn{(0, \pi)}{(0, pi)}) and exponential
#'   draws; see \code{\link{rps_from}}.
#'
#' @return \code{XdL_of} returns a list of \eqn{m} matrices;
#'   \code{resid_sgs} an \eqn{n \times m}{n x m} matrix; \code{ll_hat} and
#'   \code{ll_gauss} one number.
#'
#' @seealso \code{\link{fit_model}}
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 6, seed = 1)
#' XdL <- XdL_of(s$dat, durbin = FALSE)
#' th <- list(beta = c(1, -0.5), gamma = numeric(0), mu = 0, rho = 0.5,
#'            lambda = 0, sigma2 = 1, alpha = 1.6)
#' dim(resid_sgs(th, s$dat, XdL))
#'
#' set.seed(2)
#' U0 <- runif(2000, 0, pi); V0 <- rexp(2000)
#' ll_hat(th, s$dat, XdL, U0, V0)
#' th$alpha <- 2
#' c(ll_hat(th, s$dat, XdL, U0, V0), ll_gauss(th, s$dat, XdL))
#' @name sgs_likelihood
#' @export
XdL_of <- function(dat, durbin) lapply(seq_len(dat$m), function(j) {
  Xj <- matrix(dat$X[, , j], dat$n); if (durbin) cbind(Xj, dat$W %*% Xj) else Xj })

centre    <- function(M, tfe) if (tfe) sweep(M, 2, colMeans(M)) else M      # M_n applied to each column
logdet_ev <- function(par, ev) sum(log(abs(1 - par * ev)))
## Log-determinant term (minus log(1 - rho) and log(1 - lambda) if tfe)
ldet_term <- function(rho, lambda, dat)
  dat$m * (logdet_ev(rho, dat$ev) + logdet_ev(lambda, dat$ev) - dat$tfe * (log(1 - rho) + log(1 - lambda)))

## Residuals R_j (with M_n if tfe): n x m matrix
#' @rdname sgs_likelihood
#' @export
resid_sgs <- function(th, dat, XdL) {
  XB <- vapply(XdL, function(Z) as.numeric(Z %*% c(th$beta, th$gamma)), numeric(dat$n))
  E  <- (dat$Y - th$rho * dat$WY) - XB
  centre((E - th$lambda * (dat$W %*% E)) - (if (dat$tfe) 0 else th$mu), dat$tfe)
}


## 2. Likelihoods

## Simulated log-likelihood with fixed draws (U0, V0): smooth in alpha
#' @rdname sgs_likelihood
#' @export
ll_hat <- function(th, dat, XdL, U0, V0) {
  q <- colSums(resid_sgs(th, dat, XdL)^2); neff <- dat$neff
  if (th$alpha >= 2) return(ll_gauss(th, dat, XdL))
  Sk <- clean(rps_from(U0, V0, th$alpha / 2)); K <- length(Sk)
  lw <- -(neff / 2) * matrix(log(2 * pi * th$sigma2 * Sk), dat$m, K, byrow = TRUE) - tcrossprod(q, 1 / Sk) / (2 * th$sigma2)
  ldet_term(th$rho, th$lambda, dat) + sum(lse(lw) - log(K))
}

## Exact Gaussian log-likelihood
#' @rdname sgs_likelihood
#' @export
ll_gauss <- function(th, dat, XdL) {
  q <- colSums(resid_sgs(th, dat, XdL)^2)
  ldet_term(th$rho, th$lambda, dat) - dat$neff * dat$m / 2 * log(2 * pi * th$sigma2) - sum(q) / (2 * th$sigma2)
}


## 3. Step CM-1: weighted least squares

cm1 <- function(rho, lambda, w, dat, XdL, spec) {
  n <- dat$n; A <- diag(n) - rho * dat$W; B <- diag(n) - lambda * dat$W
  BAY <- centre(B %*% (A %*% dat$Y), dat$tfe)
  qd <- ncol(XdL[[1]]); k1 <- qd + !dat$tfe
  G <- matrix(0, k1, k1); g <- numeric(k1)
  for (j in seq_len(dat$m)) {
    Zj <- B %*% XdL[[j]]; Zj <- if (dat$tfe) centre(Zj, TRUE) else cbind(Zj, 1)
    G <- G + w[j] * crossprod(Zj); g <- g + w[j] * crossprod(Zj, BAY[, j])
  }
  d <- as.numeric(solve(G, g)); p <- dat$p
  list(beta = d[1:p], gamma = if (spec[["durbin"]]) d[p + 1:p] else numeric(0),
       mu = if (dat$tfe) 0 else d[qd + 1])
}


## 4. Monte Carlo ECM algorithm

#' Monte Carlo ECM Algorithm and Final Step
#'
#' \code{em_fit} runs the Monte Carlo expectation-conditional maximisation
#' algorithm from the starting value \code{th}. At each iteration the
#' E-step draws \code{K} values of the positive stable mixing variable and
#' computes importance weights for each replication; the conditional
#' maximisation steps then update \eqn{(\beta, \gamma, \mu)}{(beta, gamma,
#' mu)} by weighted least squares (CM-1), \eqn{\rho}{rho} (CM-2),
#' \eqn{\lambda}{lambda} (CM-3), \eqn{\sigma^2}{sigma^2} (CM-4) and
#' \eqn{\alpha}{alpha} (CM-5, using the table of log-densities). The
#' algorithm stops when the means of two successive blocks of 10 iterates
#' are close, and returns the mean of the last 10 iterates.
#'
#' \code{refine_fit} is the final step: with the other parameters fixed,
#' the simulated likelihood is maximised directly in
#' \eqn{(\log \sigma^2, \alpha)}{(log sigma^2, alpha)} using the fixed
#' draws \code{U0} and \code{V0}. The new values are kept only if they do
#' not decrease the simulated likelihood.
#'
#' Both functions are called by \code{\link{fit_model}}, which most users
#' should use.
#'
#' @param dat Data prepared by \code{\link{make_data}}.
#' @param spec One of the elements of \code{\link{SPECS}}.
#' @param th List of parameters (starting value for \code{em_fit}); see
#'   \code{\link{ll_hat}}.
#' @param tab Table of log-densities; see \code{\link{logfS_table}}.
#' @param K Number of draws in the E-step.
#' @param XdL List of design matrices; see \code{\link{XdL_of}}.
#' @param U0,V0 Fixed uniform and exponential draws; see
#'   \code{\link{rps_from}}.
#' @param control Tuning constants; see \code{\link{sgs_control}}.
#'
#' @return \code{em_fit} returns a list with components \code{theta}
#'   (list of estimates), \code{n_iter}, \code{converged}, \code{ess}
#'   (mean effective sample size of the importance weights) and
#'   \code{XdL}. \code{refine_fit} returns the list of parameters with
#'   updated \code{sigma2} and \code{alpha}.
#'
#' @seealso \code{\link{fit_model}}
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 8, seed = 1)
#' ctrl <- sgs_control(K_em = 300, K_lik = 1000, min_iter = 20, max_iter = 25)
#' th0 <- list(beta = c(0, 0), gamma = numeric(0), mu = 0, rho = 0,
#'             lambda = 0, sigma2 = median(apply(s$dat$Y, 2, var)),
#'             alpha = 1.5)
#' set.seed(2)
#' f <- em_fit(s$dat, SPECS$SAR, th0, control = ctrl)
#' c(iterations = f$n_iter, rho = f$theta$rho, alpha = f$theta$alpha)
#'
#' U0 <- runif(ctrl$K_lik, 0, pi); V0 <- rexp(ctrl$K_lik)
#' th <- refine_fit(f$theta, s$dat, f$XdL, U0, V0, control = ctrl)
#' c(sigma2 = th$sigma2, alpha = th$alpha)
#' @export
em_fit <- function(dat, spec, th, tab = logfS_table(),
                   K = if (is.null(control$K_em)) K_EM(dat$n) else control$K_em,
                   control = sgs_control()) {
  if (control$alpha_min < min(tab$al) || control$alpha_max > max(tab$al)) {
    stop("alpha_min and alpha_max must lie within the range of the table.")
  }
  XdL <- XdL_of(dat, spec[["durbin"]]); n <- dat$n; m <- dat$m; neff <- dat$neff
  hist <- NULL; ess <- NULL; converged <- FALSE
  for (it in seq_len(control$max_iter)) {
    ## 1. residuals; 2. E-step
    q  <- colSums(resid_sgs(th, dat, XdL)^2)
    Sk <- clean(rps(K, th$alpha / 2))
    P  <- post_w(q, th$sigma2, Sk, neff)
    w  <- as.numeric(P %*% (1 / Sk)); ess <- c(ess, mean(1 / rowSums(P^2)))
    ## 3. CM-1 with current (rho, lambda)
    cf <- cm1(th$rho, th$lambda, w, dat, XdL, spec)
    XB <- vapply(XdL, function(Z) as.numeric(Z %*% c(cf$beta, cf$gamma)), numeric(n))
    ## CM-2: rho, with current lambda and sigma2
    rho <- 0
    if (spec[["use_rho"]]) {
      g1 <- function(r) { E <- (dat$Y - r * dat$WY) - XB
        R <- centre(E - th$lambda * (dat$W %*% E) - cf$mu, dat$tfe)
        m * (logdet_ev(r, dat$ev) - dat$tfe * log(1 - r)) - sum(w * colSums(R^2)) / (2 * th$sigma2) }
      rho <- stats::optimize(g1, c(dat$lo, dat$hi), maximum = TRUE)$maximum
    }
    ## CM-3: lambda, with the new rho
    lambda <- 0; E <- (dat$Y - rho * dat$WY) - XB
    if (spec[["use_lambda"]]) {
      WE <- dat$W %*% E
      g2 <- function(l) m * (logdet_ev(l, dat$ev) - dat$tfe * log(1 - l)) -
        sum(w * colSums(centre(E - l * WE - cf$mu, dat$tfe)^2)) / (2 * th$sigma2)
      lambda <- stats::optimize(g2, c(dat$lo, dat$hi), maximum = TRUE)$maximum
    }
    ## CM-4: sigma2
    R <- centre(E - lambda * (dat$W %*% E) - cf$mu, dat$tfe)
    sigma2 <- sum(w * colSums(R^2)) / (neff * m)
    ## CM-5: alpha
    wk <- colSums(P); keep <- wk > 1e-12 * max(wk)
    alpha <- stats::optimize(function(al) -sum(wk[keep] * logfS(Sk[keep], al, tab)),
                             c(control$alpha_min, control$alpha_max), tol = 1e-3)$minimum
    th <- list(beta = cf$beta, gamma = cf$gamma, mu = cf$mu, rho = rho, lambda = lambda,
               sigma2 = sigma2, alpha = alpha)
    hist <- rbind(hist, unlist(th))
    ## 4. stopping rule on means of 10 iterates
    if (it >= control$min_iter) {
      last <- colMeans(hist[(it - 9):it, , drop = FALSE]); prev <- colMeans(hist[(it - 19):(it - 10), , drop = FALSE])
      if (max(abs(last - prev)) < control$tol) { converged <- TRUE; break }
    }
  }
  avg <- colMeans(hist[(nrow(hist) - 9):nrow(hist), , drop = FALSE])
  list(theta = relist_th(avg, dat$p, spec), n_iter = it, converged = converged, ess = mean(ess), XdL = XdL)
}
relist_th <- function(v, p, spec) {
  v <- unname(v); i <- 0; take <- function(k) { o <- v[i + seq_len(k)]; i <<- i + k; o }
  list(beta = take(p), gamma = if (spec[["durbin"]]) take(p) else numeric(0), mu = take(1),
       rho = take(1), lambda = take(1), sigma2 = take(1), alpha = take(1))
}

## Final step: direct maximisation in (log sigma2, alpha), fixed draws
#' @rdname em_fit
#' @export
refine_fit <- function(th, dat, XdL, U0, V0, control = sgs_control()) {
  q <- colSums(resid_sgs(th, dat, XdL)^2); neff <- dat$neff; m <- dat$m
  nll <- function(v) { Sk <- clean(rps_from(U0, V0, v[2] / 2)); K <- length(Sk)
    lw <- -(neff / 2) * matrix(v[1] + log(Sk), m, K, byrow = TRUE) - tcrossprod(q, 1 / Sk) / (2 * exp(v[1]))
    -sum(lse(lw) - log(K)) }
  st <- c(log(th$sigma2), min(th$alpha, 1.95))
  op <- tryCatch(stats::optim(st, nll, method = "L-BFGS-B", lower = c(st[1] - 4, control$alpha_min),
                              upper = c(st[1] + 4, control$alpha_ref), control = list(maxit = 50)), error = function(e) NULL)
  if (!is.null(op) && op$value <= nll(c(st[1], min(th$alpha, control$alpha_ref)))) {
    th$sigma2 <- exp(op$par[1]); th$alpha <- op$par[2]
  }
  th
}


## 5. Gaussian model: likelihood concentrated in (rho, lambda)

#' Maximum Likelihood for the Gaussian Spatial Model
#'
#' Fits the Gaussian version of the model (\eqn{\alpha = 2}{alpha = 2}) by
#' maximising the likelihood concentrated in
#' \eqn{(\rho, \lambda)}{(rho, lambda)}: for given spatial parameters the
#' regression coefficients are obtained by least squares and
#' \eqn{\sigma^2}{sigma^2} in closed form. When both spatial parameters
#' are present, the maximisation is started from each element of
#' \code{starts} and the best result is kept.
#'
#' @param dat Data prepared by \code{\link{make_data}}.
#' @param spec One of the elements of \code{\link{SPECS}}.
#' @param starts List of starting values \code{c(rho, lambda)}.
#'
#' @return A list with components \code{theta} (list of estimates, with
#'   \code{alpha = 2}), \code{ll} (maximised log-likelihood) and
#'   \code{XdL}.
#'
#' @seealso \code{\link{fit_model}}, \code{\link{ll_gauss}}
#' @examples
#' s <- sim_panel("SAR", alpha = 2, k = 5, m = 10, seed = 1)
#' g <- gauss_fit(s$dat, SPECS$SAR)
#' unlist(g$theta[c("beta", "rho", "sigma2")])
#' g$ll
#' @export
gauss_fit <- function(dat, spec, starts = list(c(0, 0), c(0.5, -0.5), c(-0.5, 0.5))) {
  XdL <- XdL_of(dat, spec[["durbin"]]); w1 <- rep(1, dat$m)
  prof <- function(rho, lambda) {
    cf <- cm1(rho, lambda, w1, dat, XdL, spec)
    th <- c(cf, list(rho = rho, lambda = lambda, sigma2 = 1, alpha = 2))
    th$sigma2 <- sum(colSums(resid_sgs(th, dat, XdL)^2)) / (dat$neff * dat$m); th }
  lc <- function(v) { th <- prof(v[1], v[2]); ll_gauss(th, dat, XdL) }
  ur <- spec[["use_rho"]]; ul <- spec[["use_lambda"]]
  if (ur && ul) {
    best <- NULL
    for (s in starts) {
      o <- stats::optim(s, function(v) -lc(v), method = "L-BFGS-B", lower = rep(dat$lo, 2), upper = rep(dat$hi, 2))
      if (is.null(best) || o$value < best$value) best <- o
    }
    v <- best$par
  } else if (ur) v <- c(stats::optimize(function(r) lc(c(r, 0)), c(dat$lo, dat$hi), maximum = TRUE, tol = 1e-8)$maximum, 0)
  else v <- c(0, stats::optimize(function(l) lc(c(0, l)), c(dat$lo, dat$hi), maximum = TRUE, tol = 1e-8)$maximum)
  th <- prof(v[1], v[2])
  list(theta = th, ll = ll_gauss(th, dat, XdL), XdL = XdL)
}


## 6. Standard errors: numerical Hessian of ll_hat
##    parametrisation (beta, gamma, [mu], [rho], [lambda], log sigma2, alpha)

num_hessian <- function(f, x, h = 1e-3 * (abs(x) + 0.1)) {
  k <- length(x); H <- matrix(0, k, k); f0 <- f(x)
  for (i in 1:k) for (j in i:k) {
    ei <- replace(numeric(k), i, h[i]); ej <- replace(numeric(k), j, h[j])
    H[i, j] <- H[j, i] <- if (i == j) (f(x + ei) - 2 * f0 + f(x - ei)) / h[i]^2 else
      (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h[i] * h[j])
  }
  H
}

## Vector of free parameters <-> list of parameters
pack_th <- function(th, spec, tfe) c(th$beta, th$gamma, if (!tfe) th$mu, if (spec[["use_rho"]]) th$rho,
                                     if (spec[["use_lambda"]]) th$lambda, log(th$sigma2), th$alpha)
unpack_th <- function(v, p, spec, tfe) {
  dur <- spec[["durbin"]]; i <- 0; tk <- function(r) { o <- v[i + seq_len(r)]; i <<- i + r; o }
  list(beta = tk(p), gamma = if (dur) tk(p) else numeric(0), mu = if (!tfe) tk(1) else 0,
       rho = if (spec[["use_rho"]]) tk(1) else 0, lambda = if (spec[["use_lambda"]]) tk(1) else 0,
       sigma2 = exp(tk(1)), alpha = tk(1))
}

#' Standard Errors from the Simulated Likelihood
#'
#' Computes standard errors from the numerical Hessian of the simulated
#' log-likelihood \code{\link{ll_hat}} at the estimate, in the
#' parametrisation \eqn{(\beta, \gamma, [\mu], [\rho], [\lambda],
#' \log\sigma^2, \alpha)}{(beta, gamma, [mu], [rho], [lambda], log
#' sigma^2, alpha)}, where the parameters in brackets are present only in
#' the specifications that use them. When \eqn{\alpha}{alpha} is on the
#' boundary (too close to 2 for a central difference), it is kept fixed
#' and gets no standard error.
#'
#' @param th List of estimates; see \code{\link{ll_hat}}.
#' @param dat Data prepared by \code{\link{make_data}}.
#' @param XdL List of design matrices; see \code{\link{XdL_of}}.
#' @param spec One of the elements of \code{\link{SPECS}}.
#' @param U0,V0 Fixed uniform and exponential draws; see
#'   \code{\link{rps_from}}. Many draws are needed for the curvature in
#'   \eqn{\alpha}{alpha} (see \code{K_se} in \code{\link{sgs_control}}).
#'
#' @return A data frame with one row per parameter and columns \code{est},
#'   \code{se} and \code{z}. The standard errors are \code{NA} if the
#'   Hessian cannot be inverted or is not negative definite. The
#'   attribute \code{"vcov"} contains the estimated covariance matrix
#'   (with zeros for a parameter kept fixed, and \code{NA} if it is not
#'   available).
#'
#' @seealso \code{\link{fit_model}}, \code{\link{effects_se}}
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 8, seed = 1)
#' XdL <- XdL_of(s$dat, FALSE)
#' th <- list(beta = c(1, -0.5), gamma = numeric(0), mu = 0, rho = 0.5,
#'            lambda = 0, sigma2 = 1, alpha = 1.6)
#' set.seed(2)
#' U0 <- runif(2000, 0, pi); V0 <- rexp(2000)
#' std_errors(th, s$dat, XdL, SPECS$SAR, U0, V0)
#' @export
std_errors <- function(th, dat, XdL, spec, U0, V0) {
  p <- dat$p; dur <- spec[["durbin"]]
  nm <- c(paste0("beta_", dat$xnames), if (dur) paste0("gamma_W", dat$xnames), if (!dat$tfe) "mu",
          if (spec[["use_rho"]]) "rho", if (spec[["use_lambda"]]) "lambda", "log_sigma2", "alpha")
  x0 <- pack_th(th, spec, dat$tfe)
  k <- length(x0); h <- 1e-3 * (abs(x0) + 0.1)
  at_bound <- x0[k] + h[k] >= 2                       # alpha on the boundary: kept fixed
  f <- function(v) ll_hat(unpack_th(v, p, spec, dat$tfe), dat, XdL, U0, V0)
  free <- if (at_bound) seq_len(k - 1) else seq_len(k)
  H <- tryCatch(num_hessian(function(x) { v <- x0; v[free] <- x; f(v) }, x0[free], h[free]), error = function(e) NULL)
  se <- rep(NA_real_, k)
  vc <- matrix(NA_real_, k, k, dimnames = list(nm, nm))
  if (!is.null(H) && all(is.finite(H))) {
    V <- tryCatch(solve(-H), error = function(e) NULL)
    if (!is.null(V)) { vc[] <- 0; vc[free, free] <- V }
    if (!is.null(V) && all(diag(V) > 0)) se[free] <- sqrt(diag(V))
  }
  out <- data.frame(est = x0, se = se, z = x0 / se, row.names = nm)
  attr(out, "vcov") <- vc
  out
}


## 7. Complete fit of a model: SGS (several starts) + Gaussian

#' Fit a Sub-Gaussian Stable Spatial Model
#'
#' Fits one of the six spatial specifications of \code{\link{SPECS}} with
#' sub-Gaussian \eqn{\alpha}{alpha}-stable errors,
#' \deqn{y_j = \rho W y_j + X_j \beta + W X_j \gamma + u_j, \qquad
#'   u_j = \lambda W u_j + \mu_j 1 + \sqrt{S_j}\,\varepsilon_j,}{y_j = rho W y_j + X_j beta + W X_j gamma + u_j,   u_j = lambda W u_j + mu_j 1 + sqrt(S_j) eps_j,}
#' for the replications \eqn{j = 1, \dots, m}, where
#' \eqn{\varepsilon_j \sim N(0, \sigma^2 I_n)}{eps_j ~ N(0, sigma^2 I_n)}
#' and the \eqn{S_j} are independent positive stable variables with index
#' \eqn{\alpha/2}{alpha/2}. The same mixing variable multiplies all the
#' units of a replication, so that the errors of a replication are jointly
#' sub-Gaussian stable; \eqn{\alpha = 2}{alpha = 2} gives the Gaussian
#' model.
#'
#' The function runs the Monte Carlo ECM algorithm (\code{\link{em_fit}})
#' followed by the final step (\code{\link{refine_fit}}), from several
#' starting values of \eqn{(\rho, \lambda)}{(rho, lambda)} when both are
#' present, and keeps the run with the largest simulated likelihood. It
#' also fits the corresponding Gaussian model (\code{\link{gauss_fit}}),
#' computes the likelihood ratio statistic of \eqn{\alpha = 2}{alpha = 2},
#' the standard errors (\code{\link{std_errors}}) and the posterior
#' medians of the mixing variables (\code{\link{post_S}}).
#'
#' With the default \code{\link{sgs_control}} a fit can take from several
#' seconds to several minutes, mostly for the standard errors.
#'
#' @param dat Data prepared by \code{\link{make_data}}.
#' @param name Name of the specification: \code{"SAR"}, \code{"SEM"},
#'   \code{"SDM"}, \code{"SDEM"}, \code{"SAC"} or \code{"GNS"}.
#' @param tab Table of log-densities; see \code{\link{logfS_table}}.
#' @param seed Optional integer. If not \code{NULL}, the random number
#'   generator is seeded (with \code{seed}, \code{seed + 100 k} for the
#'   \eqn{k}-th starting value and \code{seed + 999} for the standard
#'   errors), which makes the fit reproducible and modifies the state of
#'   the generator of the session. If \code{NULL} (default) the current
#'   state of the generator is used.
#' @param rl_starts List of starting values \code{c(rho, lambda)} used
#'   when the specification has both spatial parameters.
#' @param se Logical: compute the standard errors.
#' @param control Tuning constants; see \code{\link{sgs_control}}.
#'
#' @return A list with components
#'   \item{name, spec}{the specification;}
#'   \item{th}{list of estimates (\code{beta}, \code{gamma}, \code{mu},
#'     \code{rho}, \code{lambda}, \code{sigma2}, \code{alpha});}
#'   \item{ll}{simulated log-likelihood at the estimate;}
#'   \item{ll_starts, starts}{simulated log-likelihood of each run and
#'     the starting values;}
#'   \item{n_iter, converged, ess}{number of iterations, convergence
#'     indicator and mean effective sample size of the best run;}
#'   \item{time}{total time of the runs, in seconds;}
#'   \item{gauss}{fit of the Gaussian model (see
#'     \code{\link{gauss_fit}});}
#'   \item{LR}{likelihood ratio statistic of the Gaussian model against
#'     the sub-Gaussian stable model (see \code{\link{test_gaussian}});}
#'   \item{AIC, AIC_gauss, npar}{information criteria of the two models
#'     and number of parameters of the sub-Gaussian stable model;}
#'   \item{se}{data frame of estimates, standard errors and z statistics
#'     (if \code{se = TRUE});}
#'   \item{vcov}{covariance matrix of the estimates, in the
#'     parametrisation of \code{\link{std_errors}} (if
#'     \code{se = TRUE});}
#'   \item{postS}{matrix with, for each replication, the posterior median
#'     of \eqn{S_j} and \eqn{E(1/S_j \mid y_j)}{E(1/S_j | y_j)};}
#'   \item{xnames, tfe}{names of the covariates and type of intercept.}
#'
#' @references Manou-Abi, S. M., Atchade, N., Ayecoro, M. C. and Kpatinvo,
#'   P. (2026). Sub-Gaussian stable spatial modelling: general nesting
#'   structures, EM estimation and regularization. Preprint.
#' @seealso \code{\link{summary_table}}, \code{\link{effects_sgs}},
#'   \code{\link{effects_se}}, \code{\link{lr_test}}
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 8, seed = 1)
#' # small numbers of draws and iterations, to keep the example fast
#' ctrl <- sgs_control(K_em = 300, K_lik = 1000, K_se = 2000,
#'                     min_iter = 20, max_iter = 25)
#' fit <- fit_model(s$dat, "SAR", seed = 1, control = ctrl)
#' fit$se
#' fit$LR
#' effects_sgs(fit$th, s$dat$W, s$dat$xnames)
#' @export
fit_model <- function(dat, name, tab = logfS_table(), seed = NULL,
                      rl_starts = list(c(0, 0), c(0.5, -0.5), c(-0.5, 0.5)),
                      se = TRUE, control = sgs_control()) {
  if (!is.character(name) || length(name) != 1L || !(name %in% names(SPECS))) {
    stop("name must be one of: ", paste(names(SPECS), collapse = ", "), ".")
  }
  spec <- SPECS[[name]]; p <- dat$p
  if (!is.null(seed)) set.seed(seed)
  U0 <- stats::runif(control$K_lik, 0, pi); V0 <- stats::rexp(control$K_lik)
  s0 <- stats::median(apply(dat$Y, 2, stats::var))
  starts <- if (spec[["use_rho"]] && spec[["use_lambda"]]) rl_starts else list(c(0, 0))
  runs <- lapply(seq_along(starts), function(k) {
    th0 <- list(beta = rep(0, p), gamma = if (spec[["durbin"]]) rep(0, p) else numeric(0), mu = 0,
                rho = starts[[k]][1], lambda = starts[[k]][2], sigma2 = s0, alpha = 1.5)
    if (!is.null(seed)) set.seed(seed + 100 * k)
    t0 <- proc.time()[[3]]
    f  <- em_fit(dat, spec, th0, tab, control = control)
    th <- refine_fit(f$theta, dat, f$XdL, U0, V0, control = control)
    list(th = th, ll = ll_hat(th, dat, f$XdL, U0, V0), n_iter = f$n_iter, converged = f$converged,
         ess = f$ess, XdL = f$XdL, time = proc.time()[[3]] - t0, start = starts[[k]])
  })
  lls  <- sapply(runs, `[[`, "ll"); best <- runs[[which.max(lls)]]
  g    <- gauss_fit(dat, spec)
  ## Gaussian model parameters: beta, gamma, mu (no replication effects), rho, lambda, sigma2
  ## (keep the parentheses around !dat$tfe)
  npar <- p * (1 + spec[["durbin"]]) + (!dat$tfe) + spec[["use_rho"]] + spec[["use_lambda"]] + 1
  out <- list(name = name, spec = spec, th = best$th, ll = best$ll, ll_starts = lls,
              starts = starts, n_iter = best$n_iter, converged = best$converged, ess = best$ess,
              time = sum(sapply(runs, `[[`, "time")),
              gauss = g, LR = max(0, 2 * (best$ll - g$ll)),
              AIC = -2 * best$ll + 2 * (npar + 1), AIC_gauss = -2 * g$ll + 2 * npar, npar = npar + 1)
  if (se) { if (!is.null(seed)) set.seed(seed + 999)
    U1 <- stats::runif(control$K_se, 0, pi); V1 <- stats::rexp(control$K_se)
    out$se <- std_errors(best$th, dat, best$XdL, spec, U1, V1)
    out$vcov <- attr(out$se, "vcov"); attr(out$se, "vcov") <- NULL }
  out$postS <- post_S(best$th, dat, best$XdL, U0, V0, control = control)
  out$xnames <- dat$xnames; out$tfe <- dat$tfe
  out
}

#' Posterior Distribution of the Mixing Variables
#'
#' For each replication \eqn{j}, computes the posterior median of the
#' positive stable mixing variable \eqn{S_j} given the data, and
#' \eqn{E(1/S_j \mid y_j)}{E(1/S_j | y_j)}, at the parameter value
#' \code{th}. A large value of \eqn{S_j} flags a replication (for instance
#' a period of a panel) with unusually dispersed errors. When
#' \eqn{\alpha}{alpha} is at its upper bound the model is Gaussian and
#' both quantities equal 1.
#'
#' @param th List of parameters; see \code{\link{ll_hat}}.
#' @param dat Data prepared by \code{\link{make_data}}.
#' @param XdL List of design matrices; see \code{\link{XdL_of}}.
#' @param U0,V0 Fixed uniform and exponential draws; see
#'   \code{\link{rps_from}}.
#' @param control Tuning constants; see \code{\link{sgs_control}}.
#'
#' @return A matrix with \eqn{m} rows and columns \code{S_med} and
#'   \code{E_invS}.
#'
#' @seealso \code{\link{fit_model}}
#' @examples
#' s <- sim_panel("SAR", alpha = 1.4, k = 4, m = 8, seed = 3)
#' XdL <- XdL_of(s$dat, FALSE)
#' th <- list(beta = c(1, -0.5), gamma = numeric(0), mu = 0, rho = 0.5,
#'            lambda = 0, sigma2 = 1, alpha = 1.4)
#' set.seed(2)
#' U0 <- runif(5000, 0, pi); V0 <- rexp(5000)
#' cbind(post_S(th, s$dat, XdL, U0, V0), S_true = s$S)
#' @export
post_S <- function(th, dat, XdL, U0, V0, control = sgs_control()) {
  q  <- colSums(resid_sgs(th, dat, XdL)^2)
  if (th$alpha >= control$alpha_ref - 1e-6) return(cbind(S_med = rep(1, dat$m), E_invS = rep(1, dat$m)))
  Sk <- clean(rps_from(U0, V0, th$alpha / 2)); P <- post_w(q, th$sigma2, Sk, dat$neff); o <- order(Sk)
  t(apply(P, 1, function(pj) c(S_med = Sk[o][which(cumsum(pj[o]) >= 0.5)[1]], E_invS = sum(pj / Sk))))
}

#' Model Comparison Table
#'
#' Collects the main results of several fits in one table.
#'
#' @param fits Named list of fits returned by \code{\link{fit_model}}.
#'
#' @return A numeric matrix with one row per fit and columns \code{rho},
#'   \code{lambda} (\code{NA} when absent from the specification),
#'   \code{sigma2}, \code{alpha}, \code{ll_SGS}, \code{ll_Gauss},
#'   \code{LR}, \code{AIC_SGS}, \code{AIC_Gauss}, \code{iter},
#'   \code{converged} and \code{start_spread} (difference between the
#'   largest and smallest simulated log-likelihoods over the starting
#'   values).
#'
#' @examples
#' s <- sim_panel("SAR", alpha = 1.6, k = 4, m = 8, seed = 1)
#' ctrl <- sgs_control(K_em = 300, K_lik = 1000, min_iter = 20, max_iter = 25)
#' fits <- list(SAR = fit_model(s$dat, "SAR", seed = 1, se = FALSE, control = ctrl),
#'              SEM = fit_model(s$dat, "SEM", seed = 1, se = FALSE, control = ctrl))
#' round(summary_table(fits), 3)
#' @export
summary_table <- function(fits) t(sapply(fits, function(f) c(
  rho = if (f$spec[["use_rho"]]) f$th$rho else NA, lambda = if (f$spec[["use_lambda"]]) f$th$lambda else NA,
  sigma2 = f$th$sigma2, alpha = f$th$alpha, ll_SGS = f$ll, ll_Gauss = f$gauss$ll, LR = f$LR,
  AIC_SGS = f$AIC, AIC_Gauss = f$AIC_gauss, iter = f$n_iter, converged = f$converged,
  start_spread = if (length(f$ll_starts) > 1) max(f$ll_starts) - min(f$ll_starts) else 0)))
