#' Print a BOP2 count design
#'
#' Prints a compact summary of a \code{bop2count} design object. The summary
#' reports the design settings, the operating characteristics of the selected
#' design, and the leading designs in selection order. The method reads the
#' design settings from the object attributes and detects the boundary columns
#' present, so it works for every endpoint type without modification.
#'
#' @param x A \code{bop2count} object returned by \code{\link{bop2count}}.
#' @param n_show The number of top designs to display. Defaults to \code{5}.
#' @param ... Further arguments, ignored.
#'
#' @return The object \code{x}, invisibly.
#'
#' @importFrom stats pgamma qnbinom
#' @export
print.bop2count <- function(x, n_show = 5, ...) {
  d <- attr(x, "bop2count_design")
  cat("BOP2 design for a count endpoint\n")
  if (!is.null(d)) {
    if (!is.null(d$endpoint)) {
      cat(sprintf("  %-19s : %s\n", "Endpoint", d$endpoint))
    }
    fmt_rate <- function(v) formatC(v, format = "g")
    if (!is.null(d$H0) && !is.null(d$H1)) {
      cat(sprintf("  %-19s : H0 = %s, H1 = %s\n", "Rates",
                  fmt_rate(d$H0), fmt_rate(d$H1)))
    }
    if (!is.null(d$cum_n)) {
      cat(sprintf("  %-19s : %d (cumulative n: %s)\n", "Looks",
                  length(d$cum_n), paste(d$cum_n, collapse = ", ")))
    }
    if (!is.null(d$size)) {
      cat(sprintf("  %-19s : size = %g\n", "Dispersion", d$size))
    }
    if (!is.null(d$dropout) && d$dropout > 0) {
      cat(sprintf("  %-19s : %g (%s, M = %d)\n", "Dropout",
                  d$dropout, d$dropout_dist, d$M))
    }
    if (!is.null(d$direction)) {
      cat(sprintf("  %-19s : %s\n", "Direction",
                  paste(d$direction, collapse = "/")))
    }
    if (!is.null(d$t1e)) {
      cat(sprintf("  %-19s : %g\n", "Target type I error", d$t1e))
    }
    if (!is.null(d$t1e_window)) {
      cat(sprintf("  %-19s : %g\n", "Selection window", d$t1e_window))
    }
  }

  if (nrow(x) == 0) {
    cat("\n  No design met the type I error constraint.\n")
    return(invisible(x))
  }

  best <- x[1, , drop = FALSE]
  cat("\nOptimal design\n")
  cat(sprintf("  %-12s = %8s   %-7s = %8s\n", "lambda",
              sprintf("%.3f", best$lambda), "gamma", sprintf("%.3f", best$gamma)))
  fcols <- grep("^f[0-9]+$", names(x), value = TRUE)
  bnd <- NULL
  if (length(fcols) > 0) {
    bnd <- unlist(best[fcols])
  } else if (!is.null(d) && !is.null(d$offset) && !is.null(d$size) &&
             !is.null(d$phi) && !is.null(d$a) && !is.null(d$b) &&
             !is.null(d$H0) && !is.null(d$direction) && !is.null(d$cum_n)) {
    # Representative count boundary at the planned full exposure. The dropout
    # design decides on the realized exposure, so it stores no fixed integer
    # boundary. This reconstruction matches the boundary drawn by plot().
    total_n <- sum(d$n)
    recon_one <- function(cum_k) {
      Tk <- cum_k * d$offset
      ymax <- as.integer(qnbinom(1 - 1e-8, size = cum_k * d$size,
                                 mu = cum_k * d$H0 * d$offset)) + 10L
      p <- pgamma(d$phi, shape = d$a + (0:ymax), rate = d$b + Tk)
      if (d$direction == "higher") p <- 1 - p
      thr_k <- best$lambda * (cum_k / total_n) ^ best$gamma
      idx <- which(p < thr_k)
      if (length(idx) == 0) return(NA_integer_)
      if (d$direction == "lower") min(idx) - 1L else max(idx) - 1L
    }
    bnd <- vapply(d$cum_n, recon_one, integer(1))
  }
  if (!is.null(bnd)) {
    cat(sprintf("  %-12s = %s\n", "Boundary", paste(bnd, collapse = ", ")))
  }
  cat(sprintf("  %-12s = %8s   %-7s = %8s\n", "type I error",
              sprintf("%.4f", best$typeI), "power", sprintf("%.4f", best$power)))
  cat(sprintf("  %-12s = %8s   %-7s = %8s\n", "EN(H0)",
              sprintf("%.2f", best$EN_H0), "EN(H1)", sprintf("%.2f", best$EN_H1)))
  cat(sprintf("  %-12s = %8s   %-7s = %8s\n", "PET(H0)",
              sprintf("%.4f", best$PET_H0), "PET(H1)", sprintf("%.4f", best$PET_H1)))

  k <- min(n_show, nrow(x))
  cat(sprintf("\nTop %d of %d designs in selection order\n", k, nrow(x)))
  print(as.data.frame(x)[seq_len(k), , drop = FALSE])
  invisible(x)
}
