# Tests for the unified entry point bop2count(). It must dispatch to the
# complete follow-up engine when dropout is zero and to the exposure
# propagation engine when dropout is positive, forwarding all arguments.

test_that("bop2count with dropout zero reproduces the single count engine", {
  g <- seq(0, 1, length.out = 15)
  n <- c(10, 8, 8)
  rw <- bop2count(H0 = 0.8, H1 = 0.4, n = n, size = 1, lambda = g, gamma = g)
  rs <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = 1,
                         lambda = g, gamma = g)
  expect_s3_class(rw, "bop2count")
  expect_identical(attr(rw, "bop2count_design")$endpoint, "single")
  expect_true(any(grepl("^f[0-9]+$", names(rw))))
  expect_equal(rw$typeI, rs$typeI)
  expect_equal(rw$power, rs$power)
  expect_equal(rw$EN_H0, rs$EN_H0)
})

test_that("bop2count with positive dropout reproduces the dropout engine", {
  g <- seq(0, 1, length.out = 10)
  n <- c(6, 6)
  rw <- bop2count(H0 = 0.8, H1 = 0.4, n = n, size = 1, dropout = 0.2,
                  dropout_dist = "uniform", M = 3, lambda = g, gamma = g)
  rd <- bop2count_dropout(H0 = 0.8, H1 = 0.4, n = n, size = 1, dropout = 0.2,
                          dropout_dist = "uniform", M = 3, lambda = g, gamma = g)
  expect_identical(attr(rw, "bop2count_design")$endpoint, "single_dropout")
  expect_false(any(grepl("^f[0-9]+$", names(rw))))
  expect_equal(rw$typeI, rd$typeI)
  expect_equal(rw$power, rd$power)
  expect_equal(rw$EN_H1, rd$EN_H1)
})

test_that("bop2count forwards options and directions", {
  g <- seq(0, 1, length.out = 12)
  n <- c(10, 8, 8)
  # non-unit exposure is forwarded to the single engine
  rw <- bop2count(H0 = 0.8, H1 = 0.4, n = n, size = 1, offset = 2,
                  lambda = g, gamma = g)
  rs <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = 1, offset = 2,
                         lambda = g, gamma = g)
  expect_equal(rw$typeI, rs$typeI)
  # higher direction and custom target type I error
  rh <- bop2count(H0 = 0.2, H1 = 0.4, n = n, size = 1, direction = "higher",
                  t1e = 0.05, lambda = g, gamma = g)
  expect_true(all(rh$typeI <= 0.05 + 1e-9))
  expect_true(rh$power[1] >= rh$typeI[1])
  # Poisson limit
  rp <- bop2count(H0 = 0.8, H1 = 0.4, n = n, size = Inf, lambda = g, gamma = g)
  expect_true(all(rp$typeI <= 0.1 + 1e-9))
})

test_that("bop2count handles edge cases", {
  g <- seq(0, 1, length.out = 10)
  # default grids are used when lambda and gamma are NULL
  rdef <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1)
  expect_true(nrow(rdef) > 0)
  # exponential dropout dispatches
  re <- bop2count(H0 = 0.8, H1 = 0.4, n = c(6, 6), size = 1, dropout = 0.3,
                  dropout_dist = "exponential", M = 3, lambda = g, gamma = g)
  expect_identical(attr(re, "bop2count_design")$endpoint, "single_dropout")
  expect_true(all(re$typeI <= 0.1 + 1e-9))
  # an infeasible target returns an empty table with a warning
  expect_warning(rn <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1,
                                 lambda = g, gamma = g, t1e = -1))
  expect_equal(nrow(rn), 0L)
  # an invalid direction is rejected
  expect_error(bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1,
                         direction = "sideways"))
})
