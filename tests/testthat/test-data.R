test_that("mayotte has the documented structure", {
  expect_named(mayotte, c("data", "W", "covariates"))
  d <- mayotte$data
  expect_equal(dim(d), c(17L, 17L))
  expect_identical(rownames(mayotte$W), d$commune)
  expect_equal(unname(rowSums(mayotte$W)), rep(1, 17))
  A <- mayotte$W > 0
  expect_true(isSymmetric(unname(A)))
  expect_true(A["Dzaoudzi", "Mamoudzou"])               # ferry link
  expect_named(mayotte$covariates, c("dengue", "contact", "waterborne"))
  expect_true(all(unlist(mayotte$covariates) %in% names(d)))
  expect_equal(d$log_density, log(d$population / d$area))
  expect_identical(sum(d$dengue), 4743L)
})

test_that("covid_panels has the documented structure", {
  expect_named(covid_panels, c("Africa", "Europe", "Americas"))
  for (p in covid_panels) {
    expect_named(p, c("Y", "X", "W", "units", "excluded", "periods"))
    expect_identical(ncol(p$Y), 24L)
    expect_identical(nrow(p$Y), length(p$units)); expect_identical(nrow(p$X), length(p$units))
    expect_identical(colnames(p$X), c("log_gdp", "median_age", "log_density"))
    expect_equal(unname(rowSums(p$W)), rep(1, length(p$units)))
    expect_equal(unname(colMeans(p$X)), rep(0, 3), tolerance = 1e-10)
    expect_true(all(p$Y >= 0))
    d <- make_data(p$Y, p$X, p$W)
    expect_identical(d$m, 24L)
  }
  expect_identical(sapply(covid_panels, function(p) nrow(p$Y)), c(Africa = 45L, Europe = 37L, Americas = 24L))
  expect_identical(covid_panels$Europe$periods[c(1, 24)], c("2020-04", "2022-03"))
})
