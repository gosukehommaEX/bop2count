# Independent pure-R exact operating characteristics for the dropout design,
# using direct two-dimensional convolution (not the fast Fourier transform used
# by the package). This is an independent oracle for the compiled path.

conv2_direct <- function(A, B, Ymax, Umax) {
  out <- matrix(0, Ymax + 1L, Umax + 1L)
  for (bi in seq_len(nrow(B))) {
    for (bj in seq_len(ncol(B))) {
      bv <- B[bi, bj]
      if (bv == 0) next
      imax <- min(nrow(A), Ymax + 1L - (bi - 1L))
      jmax <- min(ncol(A), Umax + 1L - (bj - 1L))
      if (imax < 1L || jmax < 1L) next
      ri <- bi:(bi + imax - 1L)
      rj <- bj:(bj + jmax - 1L)
      out[ri, rj] <- out[ri, rj] + bv * A[seq_len(imax), seq_len(jmax)]
    }
  }
  out
}

make_h_2d <- function(rate, size, q, M, delta, incY) {
  h <- matrix(0, incY, M + 1L)
  yv <- 0:(incY - 1L)
  for (j in 0:M) {
    mu <- rate * j * delta
    if (mu <= 0) {
      h[1L, j + 1L] <- q[j + 1L]
    } else {
      h[, j + 1L] <- q[j + 1L] * dnbinom(yv, size = size, mu = mu)
    }
  }
  h
}

oracle_dropout <- function(lambda, gamma, rate, n, size, offset, dropout,
                           dropout_dist, M, phi, a, b, direction, Ymax) {
  delta <- offset / M
  q <- numeric(M + 1L)
  if (dropout <= 0) {
    q[M + 1L] <- 1
  } else if (dropout_dist == "uniform") {
    q[seq_len(M)] <- dropout / M
    q[M + 1L] <- 1 - dropout
  } else {
    rate_d <- -log(1 - dropout) / offset
    edges <- exp(-rate_d * (0:M) * delta)
    q[seq_len(M)] <- edges[seq_len(M)] - edges[-1L]
    q[M + 1L] <- edges[M + 1L]
  }
  cum_n <- cumsum(n)
  total_n <- sum(n)
  K <- length(n)
  Umax <- total_n * M
  Smat <- matrix(a + (0:Ymax), Ymax + 1L, Umax + 1L)
  Rmat <- matrix(b + delta * (0:Umax), Ymax + 1L, Umax + 1L, byrow = TRUE)
  post <- pgamma(phi, shape = Smat, rate = Rmat)
  if (direction == "higher") {
    post <- 1 - post
  }
  thr <- lambda * (cum_n / total_n) ^ gamma
  incY <- min(Ymax + 1L, 25L)
  h <- make_h_2d(rate, size, q, M, delta, incY)
  inc <- vector("list", K)
  for (k in seq_len(K)) {
    g <- h
    if (n[k] > 1) {
      for (i in 2:n[k]) {
        g <- conv2_direct(g, h, Ymax, Umax)
      }
    }
    inc[[k]] <- g
  }
  surv <- NULL
  pstop <- numeric(K)
  reject <- 0
  for (k in seq_len(K)) {
    surv <- if (k == 1L) inc[[1L]] else conv2_direct(surv, inc[[k]], Ymax, Umax)
    sy <- nrow(surv)
    su <- ncol(surv)
    fut <- post[seq_len(sy), seq_len(su), drop = FALSE] < thr[k]
    if (k < K) {
      pstop[k] <- sum(surv[fut])
      surv[fut] <- 0
    } else {
      reject <- sum(surv[!fut])
    }
  }
  pet <- sum(pstop[seq_len(K - 1L)])
  en <- sum(cum_n[seq_len(K - 1L)] * pstop[seq_len(K - 1L)]) + total_n * (1 - pet)
  c(reject = reject, en = en, pet = pet)
}

test_that("bop2count_dropout returns a valid design table", {
  g <- seq(0, 1, length.out = 15)
  res <- bop2count_dropout(H0 = 0.8, H1 = 0.4, n = c(6, 6), size = 1,
                           dropout = 0.2, M = 3, lambda = g, gamma = g)
  expect_s3_class(res, "bop2count")
  expect_true(all(c("lambda", "gamma", "typeI", "power",
                    "EN_H0", "EN_H1", "PET_H0", "PET_H1") %in% names(res)))
  expect_true(all(res$typeI <= 0.1 + 1e-9))
  expect_true(all(res$power >= 0 & res$power <= 1))
})

test_that("dropout engine matches an independent direct-convolution oracle", {
  g <- seq(0, 1, length.out = 15)
  n <- c(6, 6)
  size <- 1
  res <- bop2count_dropout(H0 = 0.8, H1 = 0.4, n = n, size = size,
                           dropout = 0.2, M = 3, lambda = g, gamma = g)
  lam <- res$lambda[1]
  gam <- res$gamma[1]
  o0 <- oracle_dropout(lam, gam, 0.8, n, size, 1, 0.2, "uniform", 3,
                       0.8, 0.8, 1, "lower", 80L)
  o1 <- oracle_dropout(lam, gam, 0.4, n, size, 1, 0.2, "uniform", 3,
                       0.8, 0.8, 1, "lower", 80L)
  expect_equal(res$typeI[1], unname(o0["reject"]), tolerance = 1e-5)
  expect_equal(res$power[1], unname(o1["reject"]), tolerance = 1e-5)
  expect_equal(res$EN_H0[1], unname(o0["en"]), tolerance = 1e-3)
  expect_equal(res$EN_H1[1], unname(o1["en"]), tolerance = 1e-3)
  expect_equal(res$PET_H0[1], unname(o0["pet"]), tolerance = 1e-5)
})

test_that("dropout = 0 reproduces the no-dropout single-count design", {
  g <- seq(0, 1, length.out = 15)
  n <- c(6, 6)
  size <- 1
  rs <- bop2count_single(H0 = 0.8, H1 = 0.4, n = n, size = size,
                         lambda = g, gamma = g)
  rd <- bop2count_dropout(H0 = 0.8, H1 = 0.4, n = n, size = size,
                          dropout = 0, M = 3, lambda = g, gamma = g)
  expect_equal(rd$typeI[1], rs$typeI[1], tolerance = 1e-4)
  expect_equal(rd$power[1], rs$power[1], tolerance = 1e-4)
  expect_equal(rd$EN_H0[1], rs$EN_H0[1], tolerance = 1e-3)
})

test_that("dropout design covers dropout laws, direction and edge cases", {
  g <- seq(0, 1, length.out = 8)
  n <- c(6, 6)
  # exponential dropout runs, controls type I, and stores no fixed boundary
  re <- bop2count_dropout(H0 = 0.8, H1 = 0.4, n = n, size = 1, dropout = 0.3,
                          dropout_dist = "exponential", M = 3,
                          lambda = g, gamma = g)
  expect_s3_class(re, "bop2count")
  expect_true(all(re$typeI <= 0.1 + 1e-9))
  expect_true(all(re$power >= 0 & re$power <= 1))
  expect_false(any(grepl("^f[0-9]+$", names(re))))
  expect_true(all(re$EN_H0 >= cumsum(n)[1] - 1e-6 & re$EN_H0 <= sum(n) + 1e-6))
  # the two-step rule orders the retained designs first and by descending power
  win_e <- re$typeI >= max(re$typeI) - 0.002
  expect_identical(which(win_e), seq_len(sum(win_e)))
  expect_false(is.unsorted(rev(re$power[win_e])))
  # higher direction controls type I and is internally consistent
  rh <- bop2count_dropout(H0 = 0.2, H1 = 0.4, n = n, size = 1, dropout = 0.2,
                          M = 3, direction = "higher", lambda = g, gamma = g)
  expect_true(all(rh$typeI <= 0.1 + 1e-9))
  expect_true(rh$power[1] >= rh$typeI[1])
  # an infeasible target returns an empty table with a warning
  expect_warning(rn <- bop2count_dropout(H0 = 0.8, H1 = 0.4, n = n, size = 1,
                                         dropout = 0.2, M = 3,
                                         lambda = g, gamma = g, t1e = -1))
  expect_equal(nrow(rn), 0L)
})
