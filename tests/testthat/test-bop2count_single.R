# Independent pure-R exact operating characteristics for a fixed futility
# boundary, used as an oracle to check the compiled engine. It reproduces the
# same stagewise negative binomial convolution by a direct method.

conv_trunc_r <- function(a, b, Ymax) {
  out <- numeric(Ymax + 1L)
  for (i in seq_along(a)) {
    ai <- a[i]
    if (ai == 0) next
    jmax <- min(length(b), Ymax + 2L - i)
    if (jmax < 1L) next
    out[i:(i + jmax - 1L)] <- out[i:(i + jmax - 1L)] + ai * b[seq_len(jmax)]
  }
  out
}

oracle_single <- function(fb, rate, n, size, offset, direction, Ymax) {
  cum_n <- cumsum(n)
  total_n <- sum(n)
  K <- length(n)
  y <- 0:Ymax
  cont <- dnbinom(y, size = n[1] * size, mu = n[1] * rate * offset)
  reject <- 0
  en <- 0
  pet <- 0
  for (k in seq_len(K)) {
    if (k < K) {
      fut <- if (direction == "lower") y >= fb[k] else y <= fb[k]
      m <- sum(cont[fut])
      cont[fut] <- 0
      pet <- pet + m
      en <- en + m * cum_n[k]
      inc <- dnbinom(y, size = n[k + 1] * size, mu = n[k + 1] * rate * offset)
      cont <- conv_trunc_r(cont, inc, Ymax)
    } else {
      go <- if (direction == "lower") y < fb[k] else y > fb[k]
      reject <- sum(cont[go])
      en <- en + sum(cont) * total_n
    }
  }
  c(reject = reject, en = en, pet = pet)
}

test_that("bop2count_single returns a valid design table", {
  res <- bop2count_single(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1)
  expect_s3_class(res, "bop2count")
  expect_true(all(c("lambda", "gamma", "typeI", "power",
                    "EN_H0", "EN_H1", "PET_H0", "PET_H1") %in% names(res)))
  expect_true(all(res$typeI <= 0.1 + 1e-9))
  expect_true(all(res$power >= 0 & res$power <= 1))
})

test_that("the two-step rule selects within the type I error window", {
  res <- bop2count_single(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1)
  win <- res$typeI >= max(res$typeI) - 0.002
  # the retained designs come first and the selected one leads them
  expect_identical(which(win), seq_len(sum(win)))
  expect_equal(res$power[1], max(res$power[win]))
  expect_false(is.unsorted(rev(res$power[win])))
  # a wider window can only enlarge the retained set
  res_wide <- bop2count_single(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1,
                               t1e_window = 0.01)
  expect_true(res_wide$power[1] >= res$power[1] - 1e-12)
})

test_that("the selected cutoff parameters lie inside the search grid", {
  # A selected gamma at the upper limit of the grid would mean the design is set
  # by the grid rather than by the design problem. The two-step rule keeps the
  # solution interior.
  n <- c(10, 8, 8)
  lam <- seq(0, 1, length.out = 101)
  gam <- seq(0, 1, length.out = 101)
  for (kappa in c(0.5, 1, 2)) {
    r <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = kappa,
                          lambda = lam, gamma = gam)
    expect_lt(r$gamma[1], max(gam))
    expect_lt(r$lambda[1], max(lam))
  }
})

test_that("the two-step rule uses most of the type I error budget", {
  # Maximizing power over the whole feasible set instead leaves budget unused,
  # because it favours designs that rarely stop early.
  n <- c(15, 10, 10, 10, 10)
  r <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = 1)
  expect_gt(r$typeI[1], 0.09)
  expect_lte(r$typeI[1], 0.1 + 1e-9)
  # the selected design stops early with substantial probability
  expect_gt(r$PET_H0[1], 0.5)
})

test_that("compiled engine matches an independent exact computation (lower)", {
  n <- c(10, 8, 8)
  size <- 1
  H0 <- 0.8
  H1 <- 0.4
  res <- bop2count_single(H0 = H0, H1 = H1, n = n, size = size)
  K <- length(n)
  fb <- as.integer(unlist(res[1, paste0("f", seq_len(K))]))
  o0 <- oracle_single(fb, H0, n, size, 1, "lower", 250L)
  o1 <- oracle_single(fb, H1, n, size, 1, "lower", 250L)
  expect_equal(res$typeI[1], unname(o0["reject"]), tolerance = 1e-6)
  expect_equal(res$power[1], unname(o1["reject"]), tolerance = 1e-6)
  expect_equal(res$EN_H0[1], unname(o0["en"]), tolerance = 1e-4)
  expect_equal(res$EN_H1[1], unname(o1["en"]), tolerance = 1e-4)
  expect_equal(res$PET_H0[1], unname(o0["pet"]), tolerance = 1e-6)
})

test_that("higher direction matches the independent computation", {
  n <- c(10, 8, 8)
  size <- 1
  H0 <- 0.2
  H1 <- 0.4
  res <- bop2count_single(H0 = H0, H1 = H1, n = n, size = size,
                          direction = "higher")
  expect_s3_class(res, "bop2count")
  expect_true(all(res$typeI <= 0.1 + 1e-9))
  K <- length(n)
  fb <- as.integer(unlist(res[1, paste0("f", seq_len(K))]))
  o0 <- oracle_single(fb, H0, n, size, 1, "higher", 250L)
  o1 <- oracle_single(fb, H1, n, size, 1, "higher", 250L)
  expect_equal(res$typeI[1], unname(o0["reject"]), tolerance = 1e-6)
  expect_equal(res$power[1], unname(o1["reject"]), tolerance = 1e-6)
})

test_that("operating characteristics are internally consistent", {
  n <- c(10, 8, 8)
  res <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = 1)
  expect_true(all(res$PET_H0 >= 0 & res$PET_H0 <= 1))
  expect_true(all(res$EN_H0 >= cumsum(n)[1] - 1e-9 & res$EN_H0 <= sum(n) + 1e-9))
  expect_true(res$power[1] >= res$typeI[1])
})

test_that("Poisson limit matches the independent computation", {
  n <- c(10, 8, 8)
  res <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = Inf)
  expect_s3_class(res, "bop2count")
  expect_true(all(res$typeI <= 0.1 + 1e-9))
  K <- length(n)
  fb <- as.integer(unlist(res[1, paste0("f", seq_len(K))]))
  o0 <- oracle_single(fb, 0.8, n, Inf, 1, "lower", 250L)
  expect_equal(res$typeI[1], unname(o0["reject"]), tolerance = 1e-6)
})

test_that("single count handles boundary configurations", {
  # a single look design still returns one futility column
  res1 <- bop2count_single(H0 = 0.8, H1 = 0.4, n = 30, size = 1)
  expect_true("f1" %in% names(res1))
  expect_true(all(res1$typeI <= 0.1 + 1e-9))
  # a non-unit exposure keeps type I controlled
  res_off <- bop2count_single(H0 = 0.4, H1 = 0.2, n = c(10, 8, 8), size = 1,
                              offset = 2)
  expect_true(all(res_off$typeI <= 0.1 + 1e-9))
  # an infeasible target returns an empty table with a warning
  expect_warning(res_none <- bop2count_single(H0 = 0.8, H1 = 0.4,
                                              n = c(10, 8, 8), size = 1,
                                              t1e = -1))
  expect_equal(nrow(res_none), 0L)
})
