test_that("rps_from is the Kanter transformation", {
  U <- c(0.3, 1.2, 2.5); V <- c(0.4, 1.1, 2.3); a <- 0.8
  expect_equal(rps_from(U, V, a),
               sin(a * U) / sin(U)^(1 / a) * (sin((1 - a) * U) / V)^((1 - a) / a))
  expect_equal(rps_from(U, V, 1), rep(1, 3))          # alpha = 2: no mixing
  set.seed(1); s <- rps(20000, 0.8)
  expect_true(all(s > 0))
  expect_equal(mean(1 / s), gamma(1 + 1 / 0.8), tolerance = 0.02)
  # Laplace transform exp(-t^a)
  expect_equal(mean(exp(-0.7 * s)), exp(-0.7^0.8), tolerance = 0.02)
})

test_that("the shipped table has the documented structure", {
  tab <- logfS_table()
  expect_named(tab, c("ls", "al", "L"))
  expect_equal(dim(tab$L), c(length(tab$ls), length(tab$al)))
  expect_equal(range(tab$al), c(0.30, 1.98))
  expect_false(anyNA(tab$L))
  chk <- check_table(tab, c(1.2, 1.6, 1.9, 1.98))
  expect_equal(unname(chk[, "integral"]), rep(1, 4), tolerance = 1e-3)
  expect_equal(unname(chk[, "E_invS"]), unname(chk[, "E_invS_theo"]), tolerance = 1e-3)
})

test_that("logfS interpolates the positive stable log-density", {
  s <- exp(c(-0.5, -0.1, 0, 0.5, 1))                  # points of the grid
  exact <- function(alpha) stabledist::dstable(
    s, alpha = alpha / 2, beta = 1, gamma = cos(pi * alpha / 4)^(2 / alpha),
    delta = 0, pm = 1, log = TRUE)
  expect_equal(logfS(s, 1.6), exact(1.6), tolerance = 1e-6)
  expect_equal(logfS(s, 1.2), exact(1.2), tolerance = 1e-6)
  # between two values of alpha: close to the exact value
  expect_equal(logfS(s, 1.605), exact(1.605), tolerance = 1e-3)
  # right tail beyond the grid: slope -(1 + alpha/2) in log s
  far <- exp(c(16, 17))
  expect_equal(diff(logfS(far, 1.6)), -(1 + 0.8), tolerance = 1e-8)
})

test_that("build_logfS_table computes the same values as dstable", {
  ls_grid <- seq(-2, 3, by = 0.5)
  small <- build_logfS_table(alpha_grid = c(1.5, 1.6), ls_grid = ls_grid)
  expect_equal(dim(small$L), c(length(ls_grid), 2L))
  expect_equal(small$L[, 2],
               suppressWarnings(stabledist::dstable(exp(ls_grid), alpha = 0.8, beta = 1,
                                                    gamma = cos(pi * 0.4)^(1 / 0.8), delta = 0,
                                                    pm = 1, log = TRUE)))
  tab <- logfS_table()
  i <- match(ls_grid, round(tab$ls, 10)); j <- which.min(abs(tab$al - 1.6))
  expect_equal(small$L[, 2], tab$L[i, j], tolerance = 1e-8)
  # optional cache file
  f <- tempfile(fileext = ".rds")
  t1 <- build_logfS_table(alpha_grid = c(1.5, 1.6), ls_grid = ls_grid, file = f)
  expect_true(file.exists(f))
  expect_identical(build_logfS_table(file = f), t1)
  unlink(f)
})
