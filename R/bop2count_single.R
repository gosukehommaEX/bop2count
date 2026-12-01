#' Optimal BOP2 design for a single count endpoint (exact computation)
#'
#' Computes the optimal Bayesian optimal phase II design of Zhou et al. (2017)
#' for a single count endpoint, such as the number of relapses, magnetic
#' resonance imaging lesions, or exacerbations, observed over a fixed exposure
#' per patient. The count is modelled as negative binomial with a fixed
#' dispersion \code{size}, so that a patient with exposure \code{offset} has a
#' count with mean \code{lambda offset} and variance
#' \code{lambda offset (1 + lambda offset / size)}. Setting \code{size = Inf}
#' recovers the Poisson case. The decision at each look uses the working
#' Poisson-Gamma posterior of the event rate \code{lambda}, which is conjugate
#' and gives a monotone statistic of the cumulative count. Interim looks allow
#' futility stopping only, matching the original BOP2. Overdispersion enters the
#' operating characteristics through the negative binomial data generating
#' process, which is where it drives the required sample size, while the type I
#' error is controlled exactly by calibrating the cutoff.
#'
#' The futility cutoff is \code{C_f(m) = lambda (m / N)^gamma}, where \code{m} is
#' the cumulative number of patients at a look and \code{N} is the maximum. The
#' monitored posterior quantity is \code{Pr(lambda < phi | data)} when
#' \code{direction = "lower"} (fewer events is better) and
#' \code{Pr(lambda > phi | data)} when \code{direction = "higher"} (more events
#' is better). The trial stops for futility at a look when this posterior
#' probability falls below \code{C_f(m)}. The null hypothesis is rejected when
#' the futility boundary is never crossed through the final look.
#'
#' All operating characteristics are computed exactly by propagating the
#' distribution of the cumulative count across looks. Each look convolves the
#' surviving distribution with the negative binomial increment of the newly
#' enrolled patients and peels off the futility stopping mass. The convolution
#' is carried out directly on the retained count support, so no simulation and
#' no transform-domain approximation are involved. Distinct integer boundary
#' vectors over the \code{(lambda, gamma)} grid are deduplicated before the
#' operating characteristics are evaluated, so each distinct design is evaluated
#' once.
#'
#' The design is selected by the two-step rule of Zhou et al. (2017). Among the
#' candidate designs with a type I error rate at most \code{t1e}, those whose
#' type I error rate is closest to and not higher than the largest attainable
#' value are retained, and the design with the greatest power is taken from that
#' set, with ties broken by the smaller expected sample size under the null. See
#' \code{\link{select_bop2_design}} for why the first step matters.
#'
#' @param H0 A single numeric value for the event rate under the null, per unit
#'   of exposure.
#' @param H1 A single numeric value for the event rate under the alternative,
#'   per unit of exposure. For \code{direction = "lower"} this is below
#'   \code{H0}, and for \code{direction = "higher"} it is above \code{H0}.
#' @param n A numeric vector of the additional patients enrolled at each look.
#'   The cumulative sum up to index \code{i} is the total sample size at look
#'   \code{i}. The last look is the final analysis.
#' @param size The negative binomial dispersion, held fixed. Smaller values give
#'   more overdispersion, and \code{Inf} gives the Poisson case. The variance of
#'   a per-patient count with mean \code{mu} is \code{mu (1 + mu / size)}.
#' @param offset A single numeric value for the exposure per patient, for example
#'   the follow-up duration over which events are counted. Defaults to \code{1}.
#' @param phi The rate threshold used in the monitored posterior probability.
#'   Defaults to \code{H0}.
#' @param direction A single character string. With \code{"lower"} (the default)
#'   fewer events is better and efficacy corresponds to a low rate. With
#'   \code{"higher"} more events is better.
#' @param a The shape parameter of the Gamma prior on \code{lambda}. Defaults to
#'   \code{H0}.
#' @param b The rate parameter of the Gamma prior on \code{lambda}, acting as a
#'   prior exposure. Defaults to \code{1}, so the prior mean is \code{H0 / 1}.
#' @param lambda A numeric vector of candidate \code{lambda} values for the
#'   cutoff, searched on a grid. Defaults to \code{seq(0, 1, length.out = 101)}.
#'   Values outside \code{[0, 1]} give a cutoff outside the range of a
#'   probability and are not useful.
#' @param gamma A numeric vector of candidate \code{gamma} values for the cutoff,
#'   searched on a grid. Defaults to \code{seq(0, 1, length.out = 101)}. Larger
#'   values lower the cutoff at the early looks and so make early futility
#'   stopping less likely, with the limit as \code{gamma} grows being a design
#'   that never stops early. The default upper limit of 1 keeps the cutoff at
#'   least proportional to the information fraction, which preserves the benefit
#'   of interim monitoring; values above 1 are accepted but trade a large
#'   increase in the expected sample size for a small gain in power.
#' @param t1e The target type I error rate. Only designs with a type I error rate
#'   at most \code{t1e} are returned.
#' @param t1e_window A single numeric value for the width of the type I error
#'   window used in the first step of the design selection. Candidate designs
#'   whose type I error rate is within \code{t1e_window} of the largest
#'   attainable value are retained before power is maximized. Defaults to
#'   \code{0.002}.
#' @param tol A single numeric value for the tail probability used to truncate
#'   the count support. Defaults to \code{1e-10}.
#'
#' @return A data frame of class \code{bop2count} with one row per distinct
#'   futility boundary that meets the type I error constraint. The designs
#'   retained by the first selection step come first, ordered by descending
#'   power with ties broken by ascending expected sample size under the null,
#'   and the remaining designs follow in the same order. The first row is
#'   therefore the selected design. Columns are \code{lambda},
#'   \code{gamma}, the futility boundaries \code{f1, ..., fK}, and the operating
#'   characteristics \code{typeI}, \code{power}, \code{EN_H0}, \code{EN_H1},
#'   \code{PET_H0}, \code{PET_H1}. For \code{direction = "lower"} the trial stops
#'   for futility when the cumulative count is at least \code{fk}, and the null
#'   is rejected at the final look when it is below \code{fK}. For
#'   \code{direction = "higher"} the trial stops for futility when the cumulative
#'   count is at most \code{fk}, and the null is rejected when it exceeds
#'   \code{fK}.
#'
#' @importFrom stats pgamma qnbinom
#' @keywords internal
#'
#' @references
#' Zhou, H., Lee, J. J., and Yuan, Y. (2017). BOP2: Bayesian optimal design for
#' phase II clinical trials with simple and complex endpoints.
#' \emph{Statistics in Medicine}, 36(21), 3302-3314.
bop2count_single <- function(H0, H1, n,
                             size, offset = 1,
                             phi = H0,
                             direction = c("lower", "higher"),
                             a = H0, b = 1,
                             lambda = seq(0, 1, length.out = 101),
                             gamma = seq(0, 1, length.out = 101),
                             t1e = 0.1,
                             t1e_window = 0.002,
                             tol = 1e-10) {
  direction <- match.arg(direction)
  cum_n <- cumsum(n)
  total_n <- sum(n)
  num_looks <- length(n)
  ratio <- cum_n / total_n

  # Count support upper bound, taken as the larger tail quantile across the two
  # data generating rates plus a margin.
  ymax_of <- function(rate) {
    qnbinom(1 - tol, size = total_n * size, mu = total_n * rate * offset)
  }
  Ymax <- max(ymax_of(H0), ymax_of(H1))
  Ymax <- as.integer(ceiling(Ymax * 1.1) + 5L)
  y <- 0:Ymax

  # Monotone posterior statistic at each look. It depends on the working
  # Poisson-Gamma posterior only, not on the data generating rate, so it is
  # computed once per look.
  gstat_list <- lapply(seq_len(num_looks), function(k) {
    Tk <- cum_n[k] * offset
    lower_tail <- pgamma(phi, shape = a + y, rate = b + Tk)
    if (direction == "lower") lower_tail else 1 - lower_tail
  })

  # Integer futility boundary vectors over the (lambda, gamma) grid.
  par_grid <- expand.grid(lambda = lambda, gamma = gamma)
  f_mat <- matrix(0L, nrow(par_grid), num_looks)
  for (k in seq_len(num_looks)) {
    g <- gstat_list[[k]]
    cf_k <- par_grid$lambda * ratio[k] ^ par_grid$gamma
    if (direction == "lower") {
      # g decreasing in y, futility region is y >= f_k with f_k the smallest
      # count whose statistic drops below the cutoff.
      f_mat[, k] <- vapply(cf_k, function(c0) {
        idx <- which(g < c0)
        if (length(idx)) min(idx) - 1L else Ymax + 1L
      }, integer(1))
    } else {
      # g increasing in y, futility region is y <= f_k with f_k the largest
      # count whose statistic is below the cutoff.
      f_mat[, k] <- vapply(cf_k, function(c0) {
        idx <- which(g < c0)
        if (length(idx)) max(idx) - 1L else -1L
      }, integer(1))
    }
  }

  # Deduplicate distinct boundary vectors.
  key <- apply(f_mat, 1, paste, collapse = ",")
  is_first <- !duplicated(key)
  uniq_f <- f_mat[is_first, , drop = FALSE]
  par_sel <- par_grid[is_first, , drop = FALSE]

  # Exact operating characteristics for every distinct boundary, evaluated once
  # by the compiled engine under the null and alternative rates.
  storage.mode(uniq_f) <- "integer"
  oc <- bop2count_single_oc(uniq_f, as.numeric(n), size, offset, H0, H1,
                            if (direction == "lower") 0L else 1L,
                            as.integer(Ymax))
  typeI <- oc[, "typeI"]
  power <- oc[, "power"]
  EN_H0 <- oc[, "EN_H0"]
  EN_H1 <- oc[, "EN_H1"]
  PET_H0 <- oc[, "PET_H0"]
  PET_H1 <- oc[, "PET_H1"]

  f_df <- as.data.frame(uniq_f)
  colnames(f_df) <- paste0("f", seq_len(num_looks))
  out <- cbind(lambda = par_sel$lambda, gamma = par_sel$gamma, f_df,
               typeI = typeI, power = power, EN_H0 = EN_H0, EN_H1 = EN_H1,
               PET_H0 = PET_H0, PET_H1 = PET_H1)

  keep <- !is.na(out$typeI) & out$typeI <= t1e
  out <- out[keep, , drop = FALSE]
  out <- select_bop2_design(out, t1e_window)
  if (nrow(out) == 0) {
    warning("No design met the type I error constraint t1e = ", t1e, ".")
  }

  attr(out, "bop2count_design") <- list(endpoint = "single", H0 = H0, H1 = H1,
                                         n = n, cum_n = cum_n, size = size,
                                         offset = offset, phi = phi, a = a, b = b,
                                         direction = direction, t1e = t1e,
                                         t1e_window = t1e_window)
  class(out) <- c("bop2count", "data.frame")
  out
}
