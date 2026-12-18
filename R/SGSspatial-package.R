#' SGSspatial: Sub-Gaussian Stable Spatial Models
#'
#' Spatial econometric models with sub-Gaussian
#' \eqn{\alpha}{alpha}-stable errors, for replicated or panel data on a
#' fixed set of spatial units and for disease counts.
#'
#' @section Likelihood-based estimation:
#' \code{\link{make_data}} prepares the data and \code{\link{fit_model}}
#' fits one of the six specifications of \code{\link{SPECS}} (SAR, SEM,
#' SDM, SDEM, SAC, GNS) with a Monte Carlo ECM algorithm, together with
#' the corresponding Gaussian model. \code{\link{summary_table}},
#' \code{\link{lr_test}} and \code{\link{test_gaussian}} compare models;
#' \code{\link{effects_sgs}} and \code{\link{effects_se}} give the direct,
#' indirect and total effects with their standard errors.
#' \code{\link{sim_panel}} simulates data.
#'
#' @section Bayesian estimation:
#' \code{\link{bsgs_en}} is a Metropolis-within-Gibbs sampler for the SAR
#' and SDM specifications with an Elastic Net prior, for a continuous
#' response or for Poisson counts; \code{\link{summ}},
#' \code{\link{waic_pois}} and \code{\link{rhat}} summarise its output.
#'
#' @section Data:
#' \code{\link{covid_panels}} and \code{\link{mayotte}}.
#'
#' @references Manou-Abi, S. M., Atchade, N., Ayecoro, M. C. and Kpatinvo,
#'   P. (2026). Sub-Gaussian stable spatial modelling: general nesting
#'   structures, EM estimation and regularization. Preprint.
#'
#' @importFrom stats rnorm runif rgamma rexp quantile sd var dpois
#' @importFrom utils modifyList
#' @keywords internal
"_PACKAGE"
