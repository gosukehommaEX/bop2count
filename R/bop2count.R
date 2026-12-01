#' Optimal BOP2 design for a count endpoint
#'
#' Computes the optimal Bayesian optimal phase II design for a single count
#' endpoint, with or without patient dropout. This is the main entry point of
#' the package. When \code{dropout} is zero the design assumes complete
#' follow-up and is evaluated by the exact single count engine, which returns a
#' fixed integer futility boundary. When \code{dropout} is positive the decision
#' conditions on the realized exposure and the design is evaluated by the
#' exposure propagation engine. The single interface removes the need to choose
#' between two functions depending on whether dropout is present.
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
#'   more overdispersion, and \code{Inf} gives the Poisson case.
#' @param offset A single numeric value for the exposure per completing patient.
#'   Defaults to \code{1}.
#' @param dropout The probability that a patient drops out before completing the
#'   planned exposure. Defaults to \code{0}, which gives the complete follow-up
#'   design.
#' @param dropout_dist A single character string for the timing of dropout,
#'   either \code{"uniform"} over the follow-up or \code{"exponential"}. Used
#'   only when \code{dropout} is positive.
#' @param M The number of discrete exposure units the follow-up is divided into.
#'   Used only when \code{dropout} is positive. Defaults to \code{4}.
#' @param phi The rate threshold used in the monitored posterior probability.
#'   Defaults to \code{H0}.
#' @param direction A single character string. With \code{"lower"} (the default)
#'   fewer events is better. With \code{"higher"} more events is better.
#' @param a The shape parameter of the Gamma prior on the rate. Defaults to
#'   \code{H0}.
#' @param b The rate parameter of the Gamma prior on the rate. Defaults to
#'   \code{1}.
#' @param lambda A numeric vector of candidate values for the cutoff, searched on
#'   a grid. When \code{NULL} the engine default grid is used.
#' @param gamma A numeric vector of candidate values for the cutoff, searched on
#'   a grid. When \code{NULL} the engine default grid is used.
#' @param t1e The target type I error rate. Only designs with a type I error rate
#'   at most \code{t1e} are returned.
#' @param t1e_window A single numeric value for the width of the type I error
#'   window used in the first step of the design selection. When \code{NULL} the
#'   engine default is used.
#' @param tol A single numeric value for the tail probability used to truncate
#'   the count support. When \code{NULL} the engine default is used.
#'
#' @return A data frame of class \code{bop2count} with one row per design that
#'   meets the type I error constraint, ordered so that the first row is the
#'   design selected by the two-step rule of Zhou et al. (2017). See
#'   \code{\link{select_bop2_design}} for the selection rule and
#'   \code{\link{bop2count_single}} and \code{\link{bop2count_dropout}} for the
#'   columns returned in each case.
#'
#' @seealso \code{\link{bop2count_single}} and \code{\link{bop2count_dropout}}
#'   for the underlying engines, and \code{\link{select_bop2_design}} for the
#'   design selection rule.
#'
#' @export
#'
#' @examples
#' # Complete follow-up, fewer events is better, moderate overdispersion.
#' res <- bop2count(H0 = 0.8, H1 = 0.4, n = c(15, 10, 10, 10, 10), size = 1)
#' res[1, ]
#'
#' # Same design accounting for 20 percent uniform dropout.
#' res_d <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 10, 10), size = 1,
#'                    dropout = 0.2, M = 4)
#' res_d[1, ]
bop2count <- function(H0, H1, n, size, offset = 1,
                      dropout = 0,
                      dropout_dist = c("uniform", "exponential"),
                      M = 4,
                      phi = H0,
                      direction = c("lower", "higher"),
                      a = H0, b = 1,
                      lambda = NULL, gamma = NULL,
                      t1e = 0.1, t1e_window = NULL, tol = NULL) {
  direction <- match.arg(direction)
  dropout_dist <- match.arg(dropout_dist)
  args <- list(H0 = H0, H1 = H1, n = n, size = size, offset = offset,
               phi = phi, direction = direction, a = a, b = b, t1e = t1e)
  if (!is.null(lambda)) args$lambda <- lambda
  if (!is.null(gamma)) args$gamma <- gamma
  if (!is.null(t1e_window)) args$t1e_window <- t1e_window
  if (!is.null(tol)) args$tol <- tol
  if (dropout > 0) {
    args$dropout <- dropout
    args$dropout_dist <- dropout_dist
    args$M <- M
    do.call(bop2count_dropout, args)
  } else {
    do.call(bop2count_single, args)
  }
}
