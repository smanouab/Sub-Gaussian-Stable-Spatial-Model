## Positive stable distribution: random draws and table of the log-density

gam_ps <- function(a) cos(pi * a / 2)^(1 / a)                 # a = alpha/2
clean  <- function(s) s[is.finite(s) & s > 0]
lse    <- function(M) { mx <- apply(M, 1, max); mx + log(rowSums(exp(M - mx))) }

#' Positive Stable Random Variables
#'
#' \code{rps} draws from the positive stable distribution with index
#' \eqn{a \in (0, 1)}{a in (0, 1)} and Laplace transform
#' \eqn{E\,e^{-tS} = e^{-t^a}}{E exp(-t S) = exp(-t^a)}, using the
#' representation of Kanter
#' \deqn{S = \frac{\sin(aU)}{\sin(U)^{1/a}}
#'   \left\{\frac{\sin((1 - a)U)}{V}\right\}^{(1 - a)/a},}{S = sin(a U) / sin(U)^(1/a) * (sin((1 - a) U) / V)^((1 - a)/a),}
#' with \eqn{U} uniform on \eqn{(0, \pi)}{(0, pi)} and \eqn{V} standard
#' exponential. \code{rps_from} applies the transformation to given draws
#' \code{U} and \code{V}: keeping them fixed while \code{a} varies gives
#' draws that are smooth in \code{a} (common random numbers), which is what
#' the simulated likelihood uses.
#'
#' In a sub-Gaussian stable model with stability index
#' \eqn{\alpha}{alpha}, the mixing variable has index
#' \eqn{a = \alpha/2}{a = alpha/2}.
#'
#' @param K Number of draws.
#' @param a Index of the positive stable distribution, in \code{(0, 1)}.
#' @param U Numeric vector of values in \eqn{(0, \pi)}{(0, pi)}.
#' @param V Numeric vector of positive values, of the same length as
#'   \code{U}.
#'
#' @return A numeric vector of positive values, of length \code{K} for
#'   \code{rps} and of the length of \code{U} for \code{rps_from}.
#'
#' @examples
#' set.seed(1)
#' s <- rps(10000, a = 0.8)
#' # E[1/S] = Gamma(1 + 1/a)
#' c(mean(1 / s), gamma(1 + 1 / 0.8))
#'
#' # Same uniform and exponential draws for two values of a
#' U <- runif(5, 0, pi); V <- rexp(5)
#' rbind(rps_from(U, V, 0.80), rps_from(U, V, 0.81))
#' @export
rps <- function(K, a) rps_from(stats::runif(K, 0, pi), stats::rexp(K), a)

#' @rdname rps
#' @export
rps_from <- function(U, V, a)                                   # Kanter
  (sin(a * U) / sin(U)^(1 / a)) * (sin((1 - a) * U) / V)^((1 - a) / a)

## Log-density of the positive stable distribution (exact, slow)
ldens_ps <- function(s, a)
  stabledist::dstable(s, alpha = a, beta = 1, gamma = gam_ps(a), delta = 0, pm = 1, log = TRUE)
## (the numerical warnings of dstable in the far tails are not passed on)
ld_safe <- function(s, a) { ld <- suppressWarnings(ldens_ps(s, a)); ld[!is.finite(ld)] <- -1e4; ld }

#' Table of the Log-Density of the Positive Stable Distribution
#'
#' The conditional maximisation step for the stability index needs the
#' log-density \eqn{\log f_S(s; \alpha/2)}{log f_S(s; alpha/2)} of the
#' positive stable mixing variable at many points. It is computed once on
#' a grid and then interpolated by \code{\link{logfS}}, which avoids
#' calling \code{\link[stabledist]{dstable}} inside the algorithm.
#'
#' \code{logfS_table} returns the table shipped with the package
#' (\eqn{\alpha}{alpha} from 0.30 to 1.98 by 0.01; \eqn{\log s}{log s} from
#' -8 to 15, with a finer grid between -0.5 and 0.5 since the density
#' concentrates around \eqn{s = 1} when \eqn{\alpha \to 2}{alpha -> 2}).
#' \code{build_logfS_table} computes a table on the grids supplied; with
#' the default grids this takes several minutes. Non-finite values
#' returned by \code{dstable} in the left tail are replaced by a linear
#' extrapolation, and gaps inside the grid by interpolation.
#' At least 10 points of \code{ls_grid} must give a finite value.
#' \code{check_table} checks a table numerically.
#'
#' @param alpha_grid Increasing grid of values of the stability index
#'   \eqn{\alpha}{alpha}, in \code{(0, 2)}.
#' @param ls_grid Increasing grid of values of \eqn{\log s}{log s}.
#' @param file Optional path of an \code{.rds} file: if it exists the
#'   table is read from it, otherwise the table is computed and saved to
#'   it. Nothing is written when \code{file = NULL} (default).
#' @param tab A table as returned by \code{logfS_table} or
#'   \code{build_logfS_table}.
#' @param alphas Values of \eqn{\alpha}{alpha} at which the table is
#'   checked.
#'
#' @return \code{logfS_table} and \code{build_logfS_table} return a list
#'   with components \code{ls} (grid of \eqn{\log s}{log s}), \code{al}
#'   (grid of \eqn{\alpha}{alpha}) and \code{L} (matrix of log-densities,
#'   one row per value of \code{ls} and one column per value of
#'   \code{al}). \code{check_table} returns a matrix with one row per
#'   value of \code{alphas} and columns \code{alpha}, \code{integral}
#'   (integral of the tabulated density over the grid, close to 1),
#'   \code{E_invS} (integral of \eqn{f_S(s)/s}) and \code{E_invS_theo}
#'   (its exact value \eqn{\Gamma(1 + 2/\alpha)}{Gamma(1 + 2/alpha)}).
#'
#' @seealso \code{\link{logfS}}
#' @examples
#' tab <- logfS_table()
#' str(tab)
#' round(check_table(tab), 4)
#'
#' # A small table on coarse grids
#' small <- build_logfS_table(alpha_grid = c(1.5, 1.6),
#'                            ls_grid = seq(-2, 3, by = 0.5))
#' dim(small$L)
#' @export
logfS_table <- function() logfS_tab

#' @rdname logfS_table
#' @export
build_logfS_table <- function(alpha_grid = seq(0.30, 1.98, by = 0.01),
                              ls_grid = sort(unique(c(seq(-8, -0.5, by = 0.05),
                                                      seq(-0.5, 0.5, by = 0.001),
                                                      seq(0.5, 15, by = 0.05)))),
                              file = NULL) {
  if (!is.null(file) && file.exists(file)) return(readRDS(file))
  al_grid <- alpha_grid
  L <- sapply(al_grid, function(al) {
    a  <- al / 2
    ld <- suppressWarnings(stabledist::dstable(exp(ls_grid), alpha = a, beta = 1,
                                               gamma = gam_ps(a), delta = 0,
                                               pm = 1, log = TRUE))
    ok <- which(is.finite(ld))
    if (length(ok) < 10) stop("dstable failed for alpha = ", al)
    i0 <- min(ok)                       # linear extrapolation on the left
    if (i0 > 1) {
      sl <- (ld[i0 + 1] - ld[i0]) / (ls_grid[i0 + 1] - ls_grid[i0])
      ld[1:(i0 - 1)] <- ld[i0] + sl * (ls_grid[1:(i0 - 1)] - ls_grid[i0])
    }
    bad <- !is.finite(ld)               # possible gaps inside the grid
    if (any(bad)) ld[bad] <- stats::approx(ls_grid[!bad], ld[!bad], ls_grid[bad], rule = 2)$y
    ld
  })
  tab <- list(ls = ls_grid, al = al_grid, L = L)
  if (!is.null(file)) saveRDS(tab, file)
  tab
}

#' @rdname logfS_table
#' @export
check_table <- function(tab = logfS_table(), alphas = c(0.6, 1.2, 1.6, 1.9, 1.98)) {
  t(sapply(alphas, function(al) {
    s  <- exp(tab$ls); f <- exp(logfS(s, al, tab))
    ds <- diff(s); mid <- function(v) (v[-1] + v[-length(v)]) / 2
    c(alpha = al, integral = sum(mid(f) * ds),
      E_invS = sum(mid(f / s) * ds), E_invS_theo = gamma(1 + 2 / al))
  }))
}

#' Interpolated Log-Density of the Positive Stable Mixing Variable
#'
#' Evaluates \eqn{\log f_S(s; \alpha/2)}{log f_S(s; alpha/2)}, the
#' log-density of the positive stable distribution with index
#' \eqn{\alpha/2}{alpha/2} and Laplace transform
#' \eqn{e^{-t^{\alpha/2}}}{exp(-t^(alpha/2))}, by interpolation in a table:
#' linear in \eqn{\log s}{log s}, then linear in \eqn{\alpha}{alpha}.
#' Beyond the right end of the grid the tail
#' \eqn{s^{-1-\alpha/2}}{s^(-1 - alpha/2)} is used, joined continuously.
#'
#' @param s Numeric vector of positive values.
#' @param alpha Stability index \eqn{\alpha}{alpha} (one value), within
#'   the range of the table.
#' @param tab Table of log-densities; see \code{\link{logfS_table}}.
#'
#' @return A numeric vector of the same length as \code{s}.
#'
#' @seealso \code{\link{logfS_table}}, \code{\link{rps}}
#' @examples
#' s <- c(0.2, 0.5, 1, 2, 10)
#' logfS(s, alpha = 1.6)
#' # exact values
#' stabledist::dstable(s, alpha = 0.8, beta = 1,
#'                     gamma = cos(pi * 0.8 / 2)^(1 / 0.8), delta = 0,
#'                     pm = 1, log = TRUE)
#' @export
logfS <- function(s, alpha, tab = logfS_table()) {
  ls <- log(s)
  j  <- findInterval(alpha, tab$al, all.inside = TRUE)
  w  <- (alpha - tab$al[j]) / (tab$al[j + 1] - tab$al[j])
  col_eval <- function(jj) {
    v  <- stats::approx(tab$ls, tab$L[, jj], pmin(ls, max(tab$ls)), rule = 2)$y
    hi <- ls > max(tab$ls)
    v[hi] <- tab$L[length(tab$ls), jj] - (1 + tab$al[jj] / 2) * (ls[hi] - max(tab$ls))
    v
  }
  (1 - w) * col_eval(j) + w * col_eval(j + 1)
}
