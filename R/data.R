#' Monthly COVID-19 Incidence Panels
#'
#' Three panels of monthly COVID-19 incidence, from April 2020 to March
#' 2022 (24 months), for countries of Africa, Europe and the Americas
#' that have at least one land neighbour in the panel.
#'
#' The response is \eqn{\log(1 + c)}{log(1 + c)}, where \eqn{c} is the
#' number of new confirmed cases per million inhabitants in the month
#' (sum of the daily values, negative daily corrections set to zero).
#' The covariates do not vary over time and are standardised within each
#' panel. Countries with missing covariates, with three or more months
#' without cases or without neighbours are excluded. The spatial weights
#' are the row-standardised contiguity matrices of the country polygons
#' of \code{spData::world}.
#'
#' @format A list with elements \code{Africa} (45 countries),
#'   \code{Europe} (37 countries) and \code{Americas} (24 countries), each
#'   a list with components
#'   \describe{
#'     \item{Y}{matrix of the response, countries in rows and months in
#'       columns;}
#'     \item{X}{matrix of standardised covariates: \code{log_gdp} (log of
#'       the gross domestic product per capita), \code{median_age} and
#'       \code{log_density} (log of the population density);}
#'     \item{W}{row-standardised contiguity matrix;}
#'     \item{units}{names of the countries;}
#'     \item{excluded}{names of the excluded countries;}
#'     \item{periods}{months, as \code{"YYYY-MM"}.}
#'   }
#' @source Our World in Data COVID-19 dataset
#'   (\url{https://github.com/owid/covid-19-data}), licensed under CC BY
#'   4.0; confirmed cases from the COVID-19 Data Repository of the Center
#'   for Systems Science and Engineering at Johns Hopkins University.
#' @examples
#' sapply(covid_panels, function(d) dim(d$Y))
#' d <- covid_panels$Europe
#' dat <- make_data(d$Y, d$X, d$W, tfe = TRUE)
#' matplot(t(d$Y), type = "l", lty = 1, col = "grey40",
#'         xlab = "Month", ylab = "log(1 + cases per million)")
"covid_panels"

#' Infectious Diseases in the Communes of Mayotte
#'
#' Counts of cases of three groups of infectious diseases in the 17
#' communes of Mayotte, with covariates describing housing, sanitation,
#' the environment and access to care, and the spatial weight matrix of
#' the communes.
#'
#' @format A list with components
#'   \describe{
#'     \item{data}{a data frame with 17 rows and the variables
#'       \describe{
#'         \item{commune}{name of the commune;}
#'         \item{population}{number of inhabitants;}
#'         \item{area}{area, in square kilometres;}
#'         \item{dengue, contact, waterborne}{numbers of cases of dengue,
#'           of diseases transmitted by contact and of waterborne
#'           diseases;}
#'         \item{log_waste}{log of the number of waste items recorded;}
#'         \item{rain_days}{number of days of rain;}
#'         \item{log_density}{log of the population density;}
#'         \item{metal_roof_share}{share of dwellings made of sheet
#'           metal;}
#'         \item{indoor_water, indoor_wc, bathroom}{shares of dwellings
#'           with indoor water, with an indoor toilet and with a bathroom
#'           or shower;}
#'         \item{ground_drainage}{share of dwellings whose waste water is
#'           discharged onto the ground;}
#'         \item{waste_bin}{share of dwellings with a waste bin;}
#'         \item{persons_per_dwelling}{mean number of persons per
#'           dwelling;}
#'         \item{doctors_10k}{number of private practitioners per 10,000
#'           inhabitants.}
#'       }}
#'     \item{W}{row-standardised \eqn{17 \times 17}{17 x 17} contiguity
#'       matrix of the communes, in which Dzaoudzi and Mamoudzou, which
#'       are linked by a ferry, are also neighbours;}
#'     \item{covariates}{a list giving, for each of the three groups of
#'       diseases, the names of the covariates used in the reference
#'       paper.}
#'   }
#' @source Data assembled by the authors of the reference paper; see
#'   Manou-Abi, S. M., Atchade, N., Ayecoro, M. C. and Kpatinvo, P.
#'   (2026). Sub-Gaussian stable spatial modelling: general nesting
#'   structures, EM estimation and regularization. Preprint.
#' @examples
#' d <- mayotte$data
#' # standardised incidence ratios of dengue
#' E <- d$population * sum(d$dengue) / sum(d$population)
#' round(setNames(d$dengue / E, d$commune), 2)
#' mayotte$covariates$dengue
"mayotte"
