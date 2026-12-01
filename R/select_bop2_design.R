#' Order candidate designs by the BOP2 two-step selection rule
#'
#' Implements the design selection of Zhou et al. (2017) for a fixed maximum
#' sample size. Step 2 retains the candidate designs whose type I error rate is
#' closest to and not higher than the target, taken here as the designs whose
#' type I error rate lies within \code{t1e_window} of the largest attainable
#' value. Step 3 selects from that set the design with the greatest power, with
#' ties broken by the smaller expected sample size under the null. The full
#' candidate table is returned with the retained designs first, so the first row
#' is the selected design.
#'
#' Restricting the candidate set to designs that spend essentially the whole
#' type I error budget is what makes the selection well posed. Maximizing power
#' over every design whose type I error rate is at or below the target instead
#' favours designs that stop early with vanishing probability, because the power
#' of this cutoff family increases toward the power of the single-look design as
#' the interim boundaries become extreme. The two-step rule removes that
#' degeneracy and makes the selected cutoff parameters insensitive to the upper
#' end of the search grid.
#'
#' @param out A data frame of candidate designs with columns \code{typeI},
#'   \code{power} and \code{EN_H0}, already restricted to the designs that meet
#'   the type I error constraint.
#' @param t1e_window A single numeric value for the width of the type I error
#'   window used in step 2. Smaller values tie the selection more tightly to the
#'   largest attainable type I error rate.
#'
#' @return The input data frame reordered so that the first row is the selected
#'   design, with row names dropped. An input with no rows is returned
#'   unchanged.
#'
#' @keywords internal
#'
#' @references
#' Zhou, H., Lee, J. J., and Yuan, Y. (2017). BOP2: Bayesian optimal design for
#' phase II clinical trials with simple and complex endpoints.
#' \emph{Statistics in Medicine}, 36(21), 3302-3314.
select_bop2_design <- function(out, t1e_window) {
  if (nrow(out) == 0) {
    return(out)
  }
  t_max <- max(out$typeI, na.rm = TRUE)
  in_window <- !is.na(out$typeI) & out$typeI >= t_max - t1e_window
  ord <- order(!in_window, -out$power, out$EN_H0)
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "t1e_window") <- t1e_window
  attr(out, "n_in_window") <- sum(in_window)
  out
}
