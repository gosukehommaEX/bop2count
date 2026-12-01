#' Optimal BOP2 design for a single count endpoint with dropout (exact
#' computation)
#'
#' Computes the optimal Bayesian optimal phase II design for a single count
#' endpoint observed as an event rate over patient exposure, when patients may
#' drop out before completing the planned follow-up. Follow-up is divided into
#' \code{M} equal exposure units, and each patient contributes a whole number of
#' units drawn from a dropout law. A patient who contributes \code{j} units has a
#' count with the negative binomial distribution of mean \code{lambda j delta}
#' and fixed dispersion \code{size}, where \code{delta = offset / M}. The
#' decision at each look uses the working Poisson-Gamma posterior of the rate
#' \code{lambda} given the observed total count and the observed total exposure,
#' so the boundary adapts to the realized exposure rather than the planned
#' exposure. Interim looks allow futility stopping only, matching the original
#' BOP2.
#'
#' Because the decision uses the realized exposure, the exact operating
#' characteristics are obtained by propagating the joint distribution of the
#' cumulative count and the cumulative exposure across looks. Each look convolves
#' the surviving joint distribution with the two-dimensional negative binomial
#' increment of the newly enrolled patients, then peels off the futility stopping
#' mass. The convolutions use the fast Fourier transform with zero padding sized
#' to the running support at each look, which keeps the transforms small and the
#' result free of wraparound. No simulation is used.
#'
#' The design is selected by the two-step rule of Zhou et al. (2017), as in
#' \code{\link{bop2count_single}}. See \code{\link{select_bop2_design}} for
#' details.
#'
#' @param H0 A single numeric value for the event rate under the null, per unit
#'   of exposure.
#' @param H1 A single numeric value for the event rate under the alternative,
#'   per unit of exposure.
#' @param n A numeric vector of the additional patients enrolled at each look.
#'   The cumulative sum up to index \code{i} is the total sample size at look
#'   \code{i}.
#' @param size The negative binomial dispersion, held fixed. Smaller values give
#'   more overdispersion.
#' @param offset A single numeric value for the planned exposure per completing
#'   patient. Defaults to \code{1}.
#' @param dropout The probability that a patient drops out before completing the
#'   planned exposure. Defaults to \code{0.2}.
#' @param dropout_dist A single character string for the timing of dropout,
#'   either \code{"uniform"} over the follow-up or \code{"exponential"}.
#' @param M The number of discrete exposure units the follow-up is divided into.
#'   Larger values refine the exposure resolution at a higher computation cost.
#'   Defaults to \code{4}.
#' @param phi The rate threshold used in the monitored posterior probability.
#'   Defaults to \code{H0}.
#' @param direction A single character string. With \code{"lower"} (the default)
#'   fewer events is better. With \code{"higher"} more events is better.
#' @param a The shape parameter of the Gamma prior on \code{lambda}. Defaults to
#'   \code{H0}.
#' @param b The rate parameter of the Gamma prior on \code{lambda}. Defaults to
#'   \code{1}.
#' @param lambda A numeric vector of candidate \code{lambda} values for the
#'   cutoff. Defaults to \code{seq(0, 1, length.out = 26)}. A finer grid raises
#'   the computation time because each design needs two-dimensional convolutions.
#' @param gamma A numeric vector of candidate \code{gamma} values for the cutoff.
#'   Defaults to \code{seq(0, 1, length.out = 26)}. The grid is coarser than the
#'   one used by \code{\link{bop2count_single}} for the same reason.
#' @param t1e The target type I error rate. Only designs with a type I error rate
#'   at most \code{t1e} are returned.
#' @param t1e_window A single numeric value for the width of the type I error
#'   window used in the first step of the design selection. Defaults to
#'   \code{0.002}.
#' @param tol A single numeric value for the tail probability used to truncate
#'   the count support. Defaults to \code{1e-6}.
#'
#' @return A data frame of class \code{bop2count} with one row per design that
#'   meets the type I error constraint. The designs retained by the first
#'   selection step come first, ordered by descending power with ties broken by
#'   ascending expected sample size under the null, so the first row is the
#'   selected design. Columns are \code{lambda}, \code{gamma}, and the operating
#'   characteristics \code{typeI}, \code{power}, \code{EN_H0}, \code{EN_H1},
#'   \code{PET_H0}, \code{PET_H1}.
#'
#' @importFrom stats pgamma qnbinom dnbinom fft nextn
#' @keywords internal
#'
#' @references
#' Zhou, H., Lee, J. J., and Yuan, Y. (2017). BOP2: Bayesian optimal design for
#' phase II clinical trials with simple and complex endpoints.
#' \emph{Statistics in Medicine}, 36(21), 3302-3314.
bop2count_dropout <- function(H0, H1, n,
                              size, offset = 1,
                              dropout = 0.2,
                              dropout_dist = c("uniform", "exponential"),
                              M = 4,
                              phi = H0,
                              direction = c("lower", "higher"),
                              a = H0, b = 1,
                              lambda = seq(0, 1, length.out = 26),
                              gamma = seq(0, 1, length.out = 26),
                              t1e = 0.1,
                              t1e_window = 0.002,
                              tol = 1e-6) {
  dropout_dist <- match.arg(dropout_dist)
  direction <- match.arg(direction)
  M <- as.integer(M)
  cum_n <- cumsum(n)
  total_n <- sum(n)
  num_looks <- length(n)
  ratio <- cum_n / total_n
  delta <- offset / M

  # Exposure-unit distribution q over 0, ..., M.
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

  Umax <- as.integer(total_n * M)
  Ymax <- max(qnbinom(1 - tol, size = total_n * size, mu = total_n * H0 * offset),
              qnbinom(1 - tol, size = total_n * size, mu = total_n * H1 * offset))
  Ymax <- as.integer(Ymax) + 8L
  Yn <- Ymax + 1L
  Un <- Umax + 1L

  # Posterior statistic on the (count, exposure) grid, oriented by direction.
  Smat <- matrix(a + (0:Ymax), nrow = Yn, ncol = Un)
  Rmat <- matrix(b + delta * (0:Umax), nrow = Yn, ncol = Un, byrow = TRUE)
  post <- pgamma(phi, shape = Smat, rate = Rmat)
  if (direction == "higher") {
    post <- 1 - post
  }

  # Linear two-dimensional convolution with tight zero padding, truncated to
  # (keepY, keepU).
  conv_pad <- function(A, B, keepY, keepU) {
    g0 <- nextn(nrow(A) + nrow(B) - 1L)
    g1 <- nextn(ncol(A) + ncol(B) - 1L)
    PA <- matrix(0, g0, g1)
    PA[seq_len(nrow(A)), seq_len(ncol(A))] <- A
    PB <- matrix(0, g0, g1)
    PB[seq_len(nrow(B)), seq_len(ncol(B))] <- B
    out <- Re(fft(fft(PA) * fft(PB), inverse = TRUE)) / (g0 * g1)
    out <- out[seq_len(keepY), seq_len(keepU), drop = FALSE]
    out[out < 0] <- 0
    out
  }

  # Per-patient joint distribution of (count, exposure units) for a rate.
  make_h <- function(rate, incY) {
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

  # Precompute per-look increments, their padded transforms, the running support
  # sizes and the transform sizes. All are the same across designs, so they are
  # built once per scenario.
  build <- function(rate) {
    inc <- vector("list", num_looks)
    for (k in seq_len(num_looks)) {
      nk <- n[k]
      incY <- min(Yn, as.integer(qnbinom(1 - tol, size = nk * size,
                                         mu = nk * rate * offset)) + 6L)
      h <- make_h(rate, incY)
      g <- h
      if (nk > 1) {
        for (i in 2:nk) {
          g <- conv_pad(g, h, min(Yn, nrow(g) + incY - 1L), min(Un, ncol(g) + M))
        }
      }
      inc[[k]] <- g
    }
    sY <- integer(num_looks)
    sU <- integer(num_looks)
    g0 <- integer(num_looks)
    g1 <- integer(num_looks)
    sY[1L] <- nrow(inc[[1L]])
    sU[1L] <- ncol(inc[[1L]])
    if (num_looks >= 2) {
      for (k in 2:num_looks) {
        g0[k] <- as.integer(nextn(sY[k - 1L] + nrow(inc[[k]]) - 1L))
        g1[k] <- as.integer(nextn(sU[k - 1L] + ncol(inc[[k]]) - 1L))
        sY[k] <- min(Yn, sY[k - 1L] + nrow(inc[[k]]) - 1L)
        sU[k] <- min(Un, sU[k - 1L] + ncol(inc[[k]]) - 1L)
      }
    }
    list(inc = inc, sY = sY, sU = sU, g0 = g0, g1 = g1)
  }
  B0 <- build(H0)
  B1 <- build(H1)

  par_grid <- expand.grid(lambda = lambda, gamma = gamma)
  nd <- nrow(par_grid)
  thr_mat <- matrix(0, nd, num_looks)
  for (k in seq_len(num_looks)) {
    thr_mat[, k] <- par_grid$lambda * ratio[k] ^ par_grid$gamma
  }

  typeI <- power <- EN_H0 <- EN_H1 <- PET_H0 <- PET_H1 <- rep(NA_real_, nd)

  # Type I error, expected sample size and early termination under the null for
  # every candidate design, computed by the compiled two-dimensional engine.
  o0 <- bop2count_dropout_oc(B0$inc, B0$sY, B0$sU, B0$g0, B0$g1, post, thr_mat,
                             cum_n, total_n)
  typeI <- o0[, 1L]
  EN_H0 <- o0[, 2L]
  PET_H0 <- o0[, 3L]

  # Power is evaluated only for designs meeting the type I error constraint.
  keep <- !is.na(typeI) & typeI <= t1e
  if (any(keep)) {
    o1 <- bop2count_dropout_oc(B1$inc, B1$sY, B1$sU, B1$g0, B1$g1, post,
                               thr_mat[keep, , drop = FALSE], cum_n, total_n)
    power[keep] <- o1[, 1L]
    EN_H1[keep] <- o1[, 2L]
    PET_H1[keep] <- o1[, 3L]
  }

  out <- data.frame(lambda = par_grid$lambda, gamma = par_grid$gamma,
                    typeI = typeI, power = power, EN_H0 = EN_H0, EN_H1 = EN_H1,
                    PET_H0 = PET_H0, PET_H1 = PET_H1)
  keep <- !is.na(out$typeI) & out$typeI <= t1e
  out <- out[keep, , drop = FALSE]
  out <- select_bop2_design(out, t1e_window)
  if (nrow(out) == 0) {
    warning("No design met the type I error constraint t1e = ", t1e, ".")
  }

  attr(out, "bop2count_design") <- list(endpoint = "single_dropout", H0 = H0,
                                         H1 = H1, n = n, cum_n = cum_n,
                                         size = size, offset = offset,
                                         dropout = dropout,
                                         dropout_dist = dropout_dist, M = M,
                                         delta = delta, phi = phi, a = a, b = b,
                                         direction = direction, t1e = t1e,
                                         t1e_window = t1e_window)
  class(out) <- c("bop2count", "data.frame")
  out
}
