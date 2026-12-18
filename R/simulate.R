## Simulation of spatial data with sub-Gaussian stable errors

#' Rook Contiguity Weight Matrix of a Square Grid
#'
#' Builds the row-standardised spatial weight matrix of a
#' \eqn{k \times k}{k x k} regular grid, in which two cells are neighbours
#' when they share an edge.
#'
#' @param k Number of rows and of columns of the grid.
#'
#' @return A \eqn{k^2 \times k^2}{k^2 x k^2} matrix whose rows sum to 1.
#'
#' @examples
#' W <- rook_W(3)
#' dim(W)
#' rowSums(W)
#' @export
rook_W <- function(k) {                       # k x k grid, rook contiguity
  g <- expand.grid(i = seq_len(k), j = seq_len(k))
  D <- abs(outer(g$i, g$i, "-")) + abs(outer(g$j, g$j, "-"))
  A <- (D == 1) * 1
  A / rowSums(A)
}

#' Simulate a Panel from a Sub-Gaussian Stable Spatial Model
#'
#' Simulates \eqn{m} replications of one of the six specifications of
#' \code{\link{SPECS}} on a square grid, with standard normal covariates
#' that vary across replications and sub-Gaussian
#' \eqn{\alpha}{alpha}-stable errors (see \code{\link{fit_model}} for the
#' model). The parameters that the specification does not use are set to
#' zero.
#'
#' @param name Name of the specification: \code{"SAR"}, \code{"SEM"},
#'   \code{"SDM"}, \code{"SDEM"}, \code{"SAC"} or \code{"GNS"}.
#' @param alpha Stability index, in \code{(0, 2]}; 2 gives Gaussian
#'   errors.
#' @param k Size of the grid: the number of spatial units is
#'   \eqn{n = k^2}.
#' @param m Number of replications (periods).
#' @param seed Optional integer used to seed the random number generator;
#'   if \code{NULL} (default) the current state of the generator is used.
#' @param par List of true values: \code{beta}, \code{gamma} (same length
#'   as \code{beta}), \code{rho}, \code{lambda}, \code{sigma2} and
#'   \code{mu}.
#' @param tfe Logical. If \code{TRUE} (default) each replication has its
#'   own effect \eqn{\mu_j}{mu_j}, drawn from a normal distribution with
#'   mean 0 and standard deviation \code{mu_sd}; if \code{FALSE} all
#'   replications share the intercept \code{par$mu}.
#' @param mu_sd Standard deviation of the replication-specific effects.
#'
#' @return A list with components \code{dat} (the data, prepared by
#'   \code{\link{make_data}} with the same value of \code{tfe}),
#'   \code{truth} (named vector of the true values of the parameters of
#'   the specification), \code{S} (the mixing variables) and \code{mu}
#'   (the effects of the replications).
#'
#' @seealso \code{\link{fit_model}}, \code{\link{rook_W}}
#' @examples
#' s <- sim_panel("GNS", alpha = 1.6, k = 4, m = 6, seed = 1)
#' dim(s$dat$Y)
#' s$truth
#' round(s$S, 2)
#' @export
sim_panel <- function(name, alpha, k = 6, m = 24, seed = NULL,
                      par = list(beta = c(1, -0.5), gamma = c(0.6, -0.4), rho = 0.5,
                                 lambda = -0.4, sigma2 = 1, mu = 0.5),
                      tfe = TRUE, mu_sd = 2) {
  if (!is.character(name) || length(name) != 1L || !(name %in% names(SPECS))) {
    stop("name must be one of: ", paste(names(SPECS), collapse = ", "), ".")
  }
  if (!is.null(seed)) set.seed(seed)
  spec <- SPECS[[name]]; W <- rook_W(k); n <- k^2; tp <- par; p <- length(tp$beta)
  X <- array(stats::rnorm(n * p * m), c(n, p, m), dimnames = list(NULL, paste0("x", seq_len(p)), NULL))
  g <- if (spec[["durbin"]]) tp$gamma else rep(0, p)
  r <- if (spec[["use_rho"]]) tp$rho else 0; l <- if (spec[["use_lambda"]]) tp$lambda else 0
  S <- if (alpha < 2) rps(m, alpha / 2) else rep(1, m)
  mu_j <- if (tfe) stats::rnorm(m, 0, mu_sd) else rep(tp$mu, m)   # common shocks
  Y <- sapply(1:m, function(j) {
    u <- solve(diag(n) - l * W, mu_j[j] + sqrt(S[j]) * stats::rnorm(n, 0, sqrt(tp$sigma2)))
    solve(diag(n) - r * W, matrix(X[, , j], n) %*% tp$beta + W %*% matrix(X[, , j], n) %*% g + u) })
  xn <- paste0("x", seq_len(p))
  truth <- c(stats::setNames(tp$beta, paste0("beta_", xn)),
             if (spec[["durbin"]]) stats::setNames(tp$gamma, paste0("gamma_W", xn)),
             if (!tfe) c(mu = tp$mu),
             if (spec[["use_rho"]]) c(rho = tp$rho), if (spec[["use_lambda"]]) c(lambda = tp$lambda),
             sigma2 = tp$sigma2, alpha = alpha)
  list(dat = make_data(Y, X, W, tfe = tfe), truth = truth, S = S, mu = mu_j)
}
