#' Plot a BOP2 count design
#'
#' Draws a base graphics figure for the optimal design of a \code{bop2count}
#' object. The figure can show up to four stacked panels: a header with the
#' endpoint, cutoff parameters, and hypotheses; the futility cutoff probability
#' curve across enrolled participants with the stopping region shaded; a table of
#' operating characteristics under the null and the alternative; and a table of
#' the per-look futility count boundary. The cutoff curve panel is always drawn;
#' the other three panels can be turned off individually. The method reads the
#' design settings from the object attributes and detects the boundary columns
#' present, so it works for every endpoint type without modification. For designs
#' whose boundary depends on the realized exposure, such as the dropout design,
#' the boundary shown is the representative boundary at the planned full exposure.
#'
#' @param x A \code{bop2count} object returned by \code{\link{bop2count}}.
#' @param base_size A numeric multiplier applied to all text sizes. Defaults to
#'   \code{1}, which reproduces the standard sizes.
#' @param col A named character vector of colors with names \code{neutral},
#'   \code{futility}, \code{efficacy}, and \code{accent}. Any missing name falls
#'   back to the default palette, so a subset can be supplied.
#' @param lty The line type of the cutoff curve, passed to \code{lines}. Defaults
#'   to \code{1}.
#' @param lwd The line width of the cutoff curve. Defaults to \code{2}.
#' @param show_header A single logical; whether to draw the header panel. Defaults
#'   to \code{TRUE}.
#' @param show_oc A single logical; whether to draw the operating-characteristics
#'   table. Defaults to \code{TRUE}.
#' @param show_boundary A single logical; whether to draw the boundary table.
#'   Defaults to \code{TRUE}.
#' @param ... Further arguments, currently ignored.
#'
#' @return The object \code{x}, invisibly.
#'
#' @importFrom graphics par layout plot.new plot.window polygon lines axis abline mtext text box rect
#' @importFrom grDevices adjustcolor
#' @importFrom stats pgamma qnbinom
#' @export
#'
#' @examples
#' \dontrun{
#' res <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1)
#' plot(res)
#' plot(res, base_size = 1.2, lty = 2)
#' plot(res, col = c(futility = "#B2182B"))
#' plot(res, show_header = FALSE, show_boundary = FALSE)
#' }
plot.bop2count <- function(x, base_size = 1,
                           col = c(neutral = "#444444", futility = "#D95F02",
                                   efficacy = "#1B9E77", accent = "#E7298A"),
                           lty = 1, lwd = 2,
                           show_header = TRUE, show_oc = TRUE,
                           show_boundary = TRUE, ...) {
  d <- attr(x, "bop2count_design")
  if (is.null(d) || nrow(x) == 0) {
    stop("No optimal design is available to plot.")
  }
  default_col <- c(neutral = "#444444", futility = "#D95F02",
                   efficacy = "#1B9E77", accent = "#E7298A")
  if (!is.null(col)) {
    shared <- intersect(names(col), names(default_col))
    default_col[shared] <- col[shared]
  }
  col_neutral <- default_col[["neutral"]]
  col_fut <- default_col[["futility"]]
  col_accent <- default_col[["accent"]]

  n <- d$n
  cum_n <- d$cum_n
  total_n <- sum(n)
  num_looks <- length(n)
  opt <- x[1, , drop = FALSE]
  lambda <- opt$lambda
  gamma <- opt$gamma

  endpoint_title <- function(e) {
    switch(e,
           single = "BOP2 count design (single)",
           single_dropout = "BOP2 count design (single, with dropout)",
           sprintf("BOP2 count design (%s)", e))
  }

  # Futility count boundary of the optimal design. When the design stores an
  # explicit boundary table it is used directly, otherwise the representative
  # boundary at the planned full exposure is reconstructed from the cutoff.
  recon_one <- function(cum_k) {
    Tk <- cum_k * d$offset
    ymax <- as.integer(qnbinom(1 - 1e-8, size = cum_k * d$size,
                               mu = cum_k * d$H0 * d$offset)) + 10L
    y <- 0:ymax
    p <- pgamma(d$phi, shape = d$a + y, rate = d$b + Tk)
    if (d$direction == "higher") p <- 1 - p
    thr_k <- lambda * (cum_k / total_n) ^ gamma
    idx <- which(p < thr_k)
    if (length(idx) == 0) return(NA_integer_)
    if (d$direction == "lower") min(idx) - 1L else max(idx) - 1L
  }
  fut_bnd <- NULL
  if (isTRUE(show_boundary)) {
    fcols <- grep("^f[0-9]+$", names(x), value = TRUE)
    if (length(fcols) == num_looks) {
      fut_bnd <- as.integer(unlist(opt[fcols]))
    } else {
      fut_bnd <- vapply(cum_n, recon_one, integer(1))
    }
  }

  mg <- seq(0, total_n, length.out = 400)
  cf_pct <- 100 * lambda * (mg / total_n) ^ gamma

  fmt_rate <- function(v) formatC(v, format = "g")
  draw_header <- function() {
    par(mar = c(0, 4, 1, 1))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    disp <- if (!is.null(d$size)) sprintf("size=%g", d$size) else ""
    dir_txt <- paste(d$direction, collapse = "/")
    drop_txt <- if (!is.null(d$dropout) && d$dropout > 0) {
      sprintf("Dropout: %g (%s, M=%d)", d$dropout, d$dropout_dist, d$M)
    } else {
      NULL
    }
    has_drop <- !is.null(drop_txt)
    ys <- if (has_drop) c(0.92, 0.72, 0.54, 0.36, 0.16) else c(0.92, 0.68, 0.44, 0.20)
    text(0, ys[1], endpoint_title(d$endpoint), adj = c(0, 1),
         font = 2, cex = 1.3 * base_size, col = col_neutral, xpd = NA)
    text(0, ys[2], sprintf("Cutoff: lambda=%g gamma=%g (%s, %s)",
                           lambda, gamma, disp, dir_txt),
         adj = c(0, 1), cex = 0.95 * base_size, col = col_neutral, xpd = NA)
    text(0, ys[3], sprintf("H0: rate = %s", fmt_rate(d$H0)),
         adj = c(0, 1), cex = 0.95 * base_size, col = col_neutral, xpd = NA)
    text(0, ys[4], sprintf("H1: rate = %s", fmt_rate(d$H1)),
         adj = c(0, 1), cex = 0.95 * base_size, col = col_neutral, xpd = NA)
    if (has_drop) {
      text(0, ys[5], drop_txt, adj = c(0, 1),
           cex = 0.9 * base_size, col = col_neutral, xpd = NA)
    }
  }

  draw_curve <- function() {
    par(mar = c(4, 4, 0.5, 1))
    plot.new()
    plot.window(xlim = c(0, total_n), ylim = c(0, 100))
    rect(0, 0, total_n, 100, col = adjustcolor(col_neutral, 0.10), border = NA)
    polygon(c(mg, rev(mg)), c(cf_pct, rep(0, length(mg))),
            col = adjustcolor(col_fut, 0.45), border = NA)
    lines(mg, cf_pct, col = col_fut, lwd = lwd, lty = lty)
    abline(v = cum_n, lty = 2, col = adjustcolor(col_accent, 0.7))
    axis(1, at = cum_n, col = col_neutral, col.axis = col_neutral,
         cex.axis = base_size)
    axis(2, at = seq(0, 100, 20), las = 1, col = col_neutral,
         col.axis = col_neutral, cex.axis = base_size)
    box(col = col_neutral)
    mtext("Number of enrolled participants", side = 1, line = 2.5,
          cex = 0.9 * base_size, col = col_neutral)
    mtext("Futility cutoff probability (%)", side = 2, line = 2.5,
          cex = 0.9 * base_size, col = col_neutral)
  }

  draw_oc <- function() {
    par(mar = c(0, 1, 0.5, 1))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    oc_rows <- list(
      "Early stop for futility" = c(opt$PET_H0, opt$PET_H1),
      "Average sample size" = c(opt$EN_H0, opt$EN_H1),
      "Reject null" = c(opt$typeI, opt$power)
    )
    x_label <- 0.02
    x_h0 <- 0.58
    x_h1 <- 0.82
    y0 <- 0.88
    dy <- 0.22
    text(x_h0, y0, "Under H0", font = 2, cex = base_size, col = col_neutral)
    text(x_h1, y0, "Under H1", font = 2, cex = base_size, col = col_neutral)
    rn <- names(oc_rows)
    for (i in seq_along(oc_rows)) {
      yi <- y0 - i * dy
      text(x_label, yi, rn[i], adj = c(0, 0.5), font = 3,
           cex = base_size, col = col_neutral)
      fmt <- if (rn[i] == "Average sample size") "%.2f" else "%.3f"
      text(x_h0, yi, sprintf(fmt, oc_rows[[i]][1]), cex = base_size, col = col_neutral)
      text(x_h1, yi, sprintf(fmt, oc_rows[[i]][2]), cex = base_size, col = col_neutral)
    }
  }

  draw_boundary <- function() {
    par(mar = c(0, 1, 0.5, 1))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    x_label <- 0.02
    x_cols <- seq(0.46, 0.97, length.out = num_looks)
    hdr <- c(if (num_looks > 1) paste0("IA", seq_len(num_looks - 1)) else character(0), "FA")
    y0 <- 0.82
    text(x_cols, rep(y0, num_looks), hdr, font = 2,
         cex = 0.9 * base_size, col = col_neutral)
    lbl <- "Stop for futility (count >=)"
    text(x_label, y0 - 0.32, lbl, adj = c(0, 0.5), font = 3,
         cex = 0.9 * base_size, col = col_neutral)
    for (j in seq_len(num_looks)) {
      val <- if (is.na(fut_bnd[j])) "-" else as.character(fut_bnd[j])
      text(x_cols[j], y0 - 0.32, val, cex = 0.9 * base_size, col = col_neutral)
    }
  }

  op <- par(no.readonly = TRUE)
  on.exit({
    layout(1)
    par(op)
  })

  panels <- list()
  heights <- numeric(0)
  if (isTRUE(show_header)) {
    panels <- c(panels, list(draw_header))
    heights <- c(heights, 1.5)
  }
  panels <- c(panels, list(draw_curve))
  heights <- c(heights, 2.7)
  if (isTRUE(show_oc)) {
    panels <- c(panels, list(draw_oc))
    heights <- c(heights, 1.5)
  }
  if (isTRUE(show_boundary)) {
    panels <- c(panels, list(draw_boundary))
    heights <- c(heights, 1.1)
  }

  layout(matrix(seq_along(panels), ncol = 1), heights = heights)
  for (panel in panels) {
    panel()
  }
  invisible(x)
}
