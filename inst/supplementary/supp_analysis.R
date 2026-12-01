# Supplementary analyses for the count BOP2 designs.
# (1) Exposure-resolution validation, recalibrated and fixed-boundary.
# (2) Dispersion misspecification over a grid, with a prior-averaged summary.
# (3) Working versus matched negative binomial posterior.
# (4) Continuous-time benchmark for the dropout design.
# (5) Deterministic versus Monte Carlo operating characteristics.
# (6) Sensitivity of the design selection to the search grid and the selection
#     window.
# (7) Sensitivity of the design to the working prior.
# (8) Sensitivity of a dropout design to misspecification of the dropout
#     process.
# (9) Dropout designs under a common target type I error rate and under a fixed
#     cutoff.
# Run from the package root. Writes .tex tables to inst/supplementary/results
# and the unrounded results behind them as .rds to inst/supplementary/data, so
# that the statements in the supplement can be reconciled with the values they
# describe rather than with the rounded table entries.

library(bop2count)

res_dir <- file.path("inst", "supplementary", "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
data_dir <- file.path("inst", "supplementary", "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

lam_1d <- seq(0, 1, length.out = 101)
gam_1d <- seq(0, 1, length.out = 101)
lam_2d <- seq(0, 1, length.out = 26)
gam_2d <- seq(0, 1, length.out = 26)
alpha <- 0.10
t1e_win <- 0.002

write_tex_table <- function(mat, headers, aligns, file, caption, label,
                            straddle = NULL) {
  con <- file(file, "w")
  on.exit(close(con))
  # Captions are assembled from wrapped fragments, so the terminating period is
  # added here to keep it consistent across tables.
  caption <- sub("[.[:space:]]*$", "", caption)
  writeLines("\\begin{table}[htbp]", con)
  writeLines("\\centering", con)
  writeLines(paste0("\\caption{", caption, ".}"), con)
  writeLines(paste0("\\label{", label, "}"), con)
  writeLines("\\vspace{0.6em}", con)
  # The wider tables overrun the text block at the body font size and default
  # column padding. Both settings are scoped to the table environment.
  writeLines("\\small", con)
  writeLines("\\setlength{\\tabcolsep}{4pt}", con)
  writeLines(paste0("\\begin{tabular}{", aligns, "}"), con)
  writeLines("\\hline", con)
  # A straddle heading groups the columns that share a heading, as in the
  # tables of the main article.
  if (!is.null(straddle)) {
    for (line in straddle) writeLines(line, con)
  }
  writeLines(paste0(paste(headers, collapse = " & "), " \\\\"), con)
  writeLines("\\hline", con)
  for (i in seq_len(nrow(mat))) {
    writeLines(paste0(paste(mat[i, ], collapse = " & "), " \\\\"), con)
  }
  writeLines("\\hline", con)
  writeLines("\\end{tabular}", con)
  writeLines("\\end{table}", con)
}

# Truncated discrete convolution of two count distributions.
conv_trunc <- function(a, b, Ymax) {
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

# Exact operating characteristics of a fixed integer futility boundary under
# negative binomial sampling, lower direction.
oc_boundary <- function(fb, rate, n, kappa, offset, Ymax) {
  cum_n <- cumsum(n)
  total_n <- sum(n)
  K <- length(n)
  y <- 0:Ymax
  cont <- dnbinom(y, size = n[1] * kappa, mu = n[1] * rate * offset)
  reject <- 0
  en <- 0
  pet <- 0
  for (k in seq_len(K)) {
    if (k < K) {
      fut <- y >= fb[k]
      m <- sum(cont[fut])
      cont[fut] <- 0
      pet <- pet + m
      en <- en + m * cum_n[k]
      inc <- dnbinom(y, size = n[k + 1] * kappa, mu = n[k + 1] * rate * offset)
      cont <- conv_trunc(cont, inc, Ymax)
    } else {
      reject <- sum(cont[y < fb[k]])
      en <- en + sum(cont) * total_n
    }
  }
  c(typeI = reject, en = en, pet = pet)
}

H0 <- 0.8
H1 <- 0.4
n <- c(15, 10, 10, 10, 10)

## (1) Exposure-resolution validation. The design is recalibrated at each
## resolution, and separately a boundary calibrated at a working resolution is
## reused and evaluated at finer resolutions without recalibration.
nd <- c(10, 10, 10)
# The grid starts at the resolution used for the dropout results of the main
# article, so those results are covered by the validation.
M_grid <- c(4, 8, 16, 32, 64)
Mw <- 8
recal <- do.call(rbind, lapply(M_grid, function(m) {
  r <- bop2count(H0 = H0, H1 = H1, n = nd, size = 1, dropout = 0.2,
                 dropout_dist = "uniform", M = m, lambda = lam_2d,
                 gamma = gam_2d)
  data.frame(mode = "Recalibrated", M = m, typeI = r$typeI[1],
             power = r$power[1], EN = r$EN_H0[1])
}))
fitw <- bop2count(H0 = H0, H1 = H1, n = nd, size = 1, dropout = 0.2,
                  dropout_dist = "uniform", M = Mw, lambda = lam_2d,
                  gamma = gam_2d)
lamw <- fitw$lambda[1]
gamw <- fitw$gamma[1]
fixed <- do.call(rbind, lapply(M_grid, function(m) {
  r <- bop2count(H0 = H0, H1 = H1, n = nd, size = 1, dropout = 0.2,
                 dropout_dist = "uniform", M = m, lambda = lamw, gamma = gamw,
                 t1e = 1)
  data.frame(mode = "Fixed boundary", M = m, typeI = r$typeI[1],
             power = r$power[1], EN = r$EN_H0[1])
}))
conv <- rbind(recal, fixed)
saveRDS(conv, file.path(data_dir, "supp_mconv.rds"))
lab <- conv$mode
same <- c(FALSE, lab[-1] == lab[-length(lab)])
lab[same] <- ""
mat_conv <- cbind(lab, formatC(conv$M, format = "g"),
                  formatC(conv$typeI, format = "f", digits = 3),
                  formatC(conv$power, format = "f", digits = 3),
                  formatC(conv$EN, format = "f", digits = 2))
write_tex_table(
  mat_conv,
  headers = c("Calibration", "$M$", "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$"),
  aligns = "lrrrr",
  file = file.path(res_dir, "supp_table_mconv.tex"),
  caption = paste("Exposure-resolution validation of a dropout design under a",
                  "uniform dropout of 0.2, with cumulative sample sizes 10, 20,",
                  "and 30 and a target one-sided type I error rate of 0.10. $M$ is",
                  "the number of discrete exposure units the planned follow-up is",
                  "divided into. Recalibrated selects a design at each resolution.",
                  "Fixed boundary calibrates at $M = 8$ and evaluates the",
                  "same cutoff at the other resolutions without recalibration.",
                  "${\\rm EN}_{{\\rm H}_0}$ is",
                  "the expected sample size under the null hypothesis"),
  label = "tab:mconv")

## (2) Dispersion misspecification. A boundary calibrated at dispersion 1 is
## reused and evaluated across true dispersions, summarized by a prior average.
kappa0 <- 1
fit0 <- bop2count(H0 = H0, H1 = H1, n = n, size = kappa0, lambda = lam_1d,
                  gamma = gam_1d)
lam0 <- fit0$lambda[1]
gam0 <- fit0$gamma[1]
kappa_grid <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5)
disp <- do.call(rbind, lapply(kappa_grid, function(kt) {
  r <- bop2count(H0 = H0, H1 = H1, n = n, size = kt, lambda = lam0,
                 gamma = gam0, t1e = 1)
  data.frame(kappa = kt, typeI = r$typeI[1], power = r$power[1])
}))
w <- dlnorm(kappa_grid, meanlog = log(kappa0), sdlog = 0.5)
w <- w / sum(w)
saveRDS(list(nominal = kappa0, lambda = lam0, gamma = gam0, oc = disp,
             weight = w, prior_typeI = sum(w * disp$typeI),
             prior_power = sum(w * disp$power)),
        file.path(data_dir, "supp_dispersion.rds"))
mat_disp <- rbind(
  cbind(formatC(disp$kappa, format = "g"),
        formatC(disp$typeI, format = "f", digits = 3),
        formatC(disp$power, format = "f", digits = 3)),
  c("Prior average",
    formatC(sum(w * disp$typeI), format = "f", digits = 3),
    formatC(sum(w * disp$power), format = "f", digits = 3))
)
write_tex_table(
  mat_disp,
  headers = c("$\\kappa$", "Type I error rate", "Power"),
  aligns = "rrr",
  file = file.path(res_dir, "supp_table_dispersion.tex"),
  caption = paste("Type I error rate and power of a common-exposure design",
                  "calibrated at dispersion 1 and evaluated under a range of",
                  "true dispersions, with cumulative sample sizes 15, 25, 35,",
                  "45, and 55 and a target one-sided type I error rate of 0.10.",
                  "$\\kappa$ is the true negative binomial dispersion. Prior",
                  "average weights the true dispersions by the lognormal density",
                  "with median 1 and log standard deviation 0.5, evaluated on the",
                  "eight values shown and normalized to sum to one"),
  label = "tab:disp")

## (3) Working versus matched negative binomial posterior. The working design
## uses the Poisson-Gamma statistic. The matched design orders counts by the
## posterior probability under the negative binomial likelihood, computed by
## one-dimensional quadrature over the event rate, then reuses the same cutoff
## search and the same frequentist evaluation.
kappa_m <- 1
offset_m <- 1
phi_m <- H0
a_m <- H0
b_m <- 1
Ymax_m <- 200L
cum_n <- cumsum(n)
Nm <- sum(n)
rgrid <- seq(1e-4, 20, length.out = 2000)
dr <- rgrid[2] - rgrid[1]
prior_r <- dgamma(rgrid, shape = a_m, rate = b_m)
# Matched posterior probability P(rate < phi | Y = y) for each look.
pm_mat <- matrix(0, length(cum_n), Ymax_m + 1L)
for (k in seq_along(cum_n)) {
  Tk <- cum_n[k] * offset_m
  sizek <- cum_n[k] * kappa_m
  for (y in 0:Ymax_m) {
    post <- dnbinom(y, size = sizek, mu = rgrid * Tk) * prior_r
    Z <- sum(post) * dr
    num <- sum(post[rgrid < phi_m]) * dr
    pm_mat[k, y + 1L] <- if (Z > 0) num / Z else 0
  }
}
# The matched design is searched on the same grid as the working design, so the
# comparison isolates the choice of monitoring statistic.
par_m <- expand.grid(lambda = lam_1d, gamma = gam_1d)
# Matched boundary for each cutoff pair, then deduplicate distinct boundaries.
bnd_list <- lapply(seq_len(nrow(par_m)), function(i) {
  lam <- par_m$lambda[i]
  gam <- par_m$gamma[i]
  vapply(seq_along(cum_n), function(k) {
    thr <- lam * (cum_n[k] / Nm) ^ gam
    idx <- which(pm_mat[k, ] < thr)
    if (length(idx)) min(idx) - 1L else Ymax_m + 1L
  }, integer(1))
})
keys_m <- vapply(bnd_list, paste, character(1), collapse = ",")
uniq <- !duplicated(keys_m)
uniq_bnd <- bnd_list[uniq]
uniq_par <- par_m[uniq, ]
oc_m <- t(vapply(uniq_bnd, function(fb) {
  o0 <- oc_boundary(fb, H0, n, kappa_m, offset_m, Ymax_m)
  o1 <- oc_boundary(fb, H1, n, kappa_m, offset_m, Ymax_m)
  c(typeI = o0["typeI"], power = o1["typeI"], EN_H0 = o0["en"])
}, numeric(3)))
colnames(oc_m) <- c("typeI", "power", "EN_H0")
# The matched design is selected by the same two-step rule as the package uses
# for the working design.
feas <- which(oc_m[, "typeI"] <= alpha)
t_max_m <- max(oc_m[feas, "typeI"])
cand_m <- feas[oc_m[feas, "typeI"] >= t_max_m - t1e_win]
best_m <- cand_m[which.max(oc_m[cand_m, "power"])]
matched_fb <- uniq_bnd[[best_m]]
work <- bop2count(H0 = H0, H1 = H1, n = n, size = kappa_m, lambda = lam_1d,
                  gamma = gam_1d)
work_fb <- as.integer(unlist(work[1, paste0("f", seq_along(cum_n))]))
saveRDS(data.frame(posterior = c("Working", "Matched"),
                   boundary = c(paste(work_fb, collapse = ", "),
                                paste(matched_fb, collapse = ", ")),
                   typeI = c(work$typeI[1], oc_m[best_m, "typeI"]),
                   power = c(work$power[1], oc_m[best_m, "power"]),
                   EN_H0 = c(work$EN_H0[1], oc_m[best_m, "EN_H0"])),
        file.path(data_dir, "supp_matched.rds"))
mat_match <- rbind(
  c("Working", paste(work_fb, collapse = ", "),
    formatC(work$typeI[1], format = "f", digits = 3),
    formatC(work$power[1], format = "f", digits = 3),
    formatC(work$EN_H0[1], format = "f", digits = 2)),
  c("Matched", paste(matched_fb, collapse = ", "),
    formatC(oc_m[best_m, "typeI"], format = "f", digits = 3),
    formatC(oc_m[best_m, "power"], format = "f", digits = 3),
    formatC(oc_m[best_m, "EN_H0"], format = "f", digits = 2))
)
write_tex_table(
  mat_match,
  headers = c("Posterior", "Futility boundary", "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$"),
  aligns = "llrrr",
  file = file.path(res_dir, "supp_table_matched.tex"),
  caption = paste("Selected common-exposure design under the working",
                  "Poisson-Gamma",
                  "posterior and under the matched negative binomial posterior,",
                  "at null rate 0.8, alternative rate 0.4, and dispersion 1, with",
                  "cumulative sample sizes 15, 25, 35, 45, and 55 and a target",
                  "one-sided type I error rate of 0.10. Both designs are searched",
                  "on the same cutoff grid, selected by the same two-step rule,",
                  "and evaluated under the same negative binomial sampling model,",
                  "so the comparison isolates the choice of monitoring statistic.",
                  "${\\rm EN}_{{\\rm H}_0}$ is the expected sample size under the",
                  "null hypothesis"),
  label = "tab:matched")

## (4) Continuous-time benchmark. A boundary calibrated at a working resolution
## is evaluated at increasing resolutions and against a continuous-time
## reference obtained by simulating continuous dropout times, so the discrete
## design is compared with the continuous-time process it approximates.
sim_cont <- function(rate, n, kappa, offset, zeta, dist, lam, gam, phi, a, b, B) {
  cum_n <- cumsum(n)
  N <- sum(n)
  L <- length(n)
  if (zeta <= 0) {
    expo <- matrix(offset, B, N)
  } else if (dist == "uniform") {
    drop <- matrix(runif(B * N) < zeta, B, N)
    tt <- matrix(runif(B * N, 0, offset), B, N)
    expo <- ifelse(drop, tt, offset)
  } else {
    rate_d <- -log(1 - zeta) / offset
    tt <- matrix(rexp(B * N, rate_d), B, N)
    expo <- pmin(tt, offset)
  }
  counts <- matrix(rnbinom(B * N, size = kappa, mu = rate * as.vector(expo)), B, N)
  alive <- rep(TRUE, B)
  reject <- logical(B)
  for (ell in seq_len(L)) {
    cols <- seq_len(cum_n[ell])
    Y <- rowSums(counts[, cols, drop = FALSE])
    U <- rowSums(expo[, cols, drop = FALSE])
    post <- pgamma(phi, shape = a + Y, rate = b + U)
    thr <- lam * (cum_n[ell] / N) ^ gam
    if (ell < L) {
      alive[alive & (post < thr)] <- FALSE
    } else {
      reject <- alive & (post >= thr)
    }
  }
  mean(reject)
}
Hb0 <- 0.8
Hb1 <- 0.4
nb <- c(10, 10, 10)
kb <- 1
zeta_b <- 0.4
Mgrid_b <- c(4, 8, 16, 32, 64)
B_b <- 200000
set.seed(2)
cont_tab <- do.call(rbind, lapply(c("uniform", "exponential"), function(dd) {
  fit <- bop2count(H0 = Hb0, H1 = Hb1, n = nb, size = kb, dropout = zeta_b,
                   dropout_dist = dd, M = 16, lambda = lam_2d, gamma = gam_2d)
  lamb <- fit$lambda[1]
  gamb <- fit$gamma[1]
  disc <- do.call(rbind, lapply(Mgrid_b, function(m) {
    r <- bop2count(H0 = Hb0, H1 = Hb1, n = nb, size = kb, dropout = zeta_b,
                   dropout_dist = dd, M = m, lambda = lamb, gamma = gamb, t1e = 1)
    data.frame(law = dd, resolution = as.character(m), typeI = r$typeI[1],
               power = r$power[1])
  }))
  t0 <- sim_cont(Hb0, nb, kb, 1, zeta_b, dd, lamb, gamb, Hb0, Hb0, 1, B_b)
  t1 <- sim_cont(Hb1, nb, kb, 1, zeta_b, dd, lamb, gamb, Hb0, Hb0, 1, B_b)
  rbind(disc, data.frame(law = dd, resolution = "Continuous", typeI = t0,
                         power = t1))
}))
# The Monte Carlo standard error of the continuous-time reference is stored
# alongside the estimates, since the supplement states the residual gap in units
# of that standard error.
cont_tab$mcse <- ifelse(cont_tab$resolution == "Continuous",
                        sqrt(cont_tab$power * (1 - cont_tab$power) / B_b), NA)
saveRDS(cont_tab, file.path(data_dir, "supp_continuous.rds"))
clab <- ifelse(cont_tab$law == "uniform", "Uniform", "Exponential")
csame <- c(FALSE, clab[-1] == clab[-length(clab)])
clab[csame] <- ""
mat_cont <- cbind(clab, cont_tab$resolution,
                  formatC(cont_tab$typeI, format = "f", digits = 3),
                  formatC(cont_tab$power, format = "f", digits = 3))
write_tex_table(
  mat_cont,
  headers = c("Law", "Resolution", "Type I error rate", "Power"),
  aligns = "llrr",
  file = file.path(res_dir, "supp_table_continuous.tex"),
  caption = paste("Continuous-time benchmark of a dropout design at null rate",
                  "0.8, alternative rate 0.4, dispersion 1, and a dropout",
                  "probability of 0.4, with cumulative sample sizes 10, 20, and",
                  "30. A boundary calibrated at $M = 16$ is evaluated",
                  "deterministically at each discrete resolution and against a",
                  "continuous-time reference obtained by simulating continuous",
                  "dropout times with 200,000 replicates, for which the Monte",
                  "Carlo standard error is below 0.002. Because the discrete model",
                  "counts only completed exposure units, it understates the",
                  "realized exposure and the discrete power approaches the",
                  "reference from below"),
  label = "tab:continuous")

## (5) Deterministic versus Monte Carlo. The deterministic operating
## characteristics of the working design are compared with Monte Carlo estimates
## at increasing replicate counts.
sim_reject <- function(fb, rate, n, kappa, offset, B) {
  K <- length(n)
  cum <- numeric(B)
  alive <- rep(TRUE, B)
  reject <- logical(B)
  for (k in seq_len(K)) {
    add <- matrix(rnbinom(B * n[k], size = kappa, mu = rate * offset), nrow = B)
    cum <- cum + rowSums(add)
    if (k < K) {
      alive[alive & (cum >= fb[k])] <- FALSE
    } else {
      reject <- alive & (cum < fb[K])
    }
  }
  mean(reject)
}
set.seed(1)
B_grid <- c(1e4, 1e5, 1e6)
det_typeI <- work$typeI[1]
det_power <- work$power[1]
mc <- do.call(rbind, lapply(B_grid, function(B) {
  data.frame(B = B,
             typeI = sim_reject(work_fb, H0, n, kappa_m, offset_m, B),
             power = sim_reject(work_fb, H1, n, kappa_m, offset_m, B))
}))
saveRDS(list(deterministic = c(typeI = det_typeI, power = det_power),
             boundary = work_fb, monte_carlo = mc),
        file.path(data_dir, "supp_montecarlo.rds"))
mat_mc <- rbind(
  c("Deterministic", "--",
    formatC(det_typeI, format = "f", digits = 4),
    formatC(det_power, format = "f", digits = 4)),
  cbind("Monte Carlo",
        formatC(mc$B, format = "d"),
        formatC(mc$typeI, format = "f", digits = 4),
        formatC(mc$power, format = "f", digits = 4))
)
write_tex_table(
  mat_mc,
  headers = c("Method", "Replicates", "Type I error rate", "Power"),
  aligns = "lrrr",
  file = file.path(res_dir, "supp_table_montecarlo.tex"),
  caption = paste("Deterministic operating characteristics of the selected",
                  "working design compared with Monte Carlo estimates at",
                  "increasing replicate counts, at null rate 0.8, alternative rate",
                  "0.4, and dispersion 1, with cumulative sample sizes 15, 25, 35,",
                  "45, and 55. Both methods evaluate the same integer futility",
                  paste0("boundary ", paste(work_fb, collapse = ", "))),
  label = "tab:montecarlo")

## (5b) Computational cost of the two evaluation methods. The relevant cost is
## not evaluating one design but calibrating over the whole candidate set, since
## the boundary is chosen by a grid search. The deterministic search is timed as
## it is actually run. The simulation cost is timed for one boundary under one
## rate and then projected to the full search, which needs both rates at every
## distinct boundary. The projection is exact in structure because the per
## boundary cost does not depend on which boundary is evaluated.
timed <- system.time(
  det_fit <- bop2count(H0 = H0, H1 = H1, n = n, size = kappa_m,
                       lambda = lam_1d, gamma = gam_1d)
)[["elapsed"]]
# Candidate set size: every distinct integer boundary the grid produces.
n_cand <- nrow(bop2count(H0 = H0, H1 = H1, n = n, size = kappa_m,
                         lambda = lam_1d, gamma = gam_1d, t1e = 1))
mc_one <- vapply(B_grid, function(B) {
  system.time(sim_reject(work_fb, H0, n, kappa_m, offset_m, B))[["elapsed"]]
}, numeric(1))
mc_search <- 2 * mc_one * n_cand
fmt_time <- function(s) {
  ifelse(s < 0.1, paste0(formatC(s * 1000, format = "f", digits = 0), " ms"),
         ifelse(s < 60, paste0(formatC(s, format = "f", digits = 1), " s"),
                ifelse(s < 3600, paste0(formatC(s / 60, format = "f", digits = 1), " min"),
                       paste0(formatC(s / 3600, format = "f", digits = 1), " h"))))
}
saveRDS(list(n_candidate = n_cand, det_total = timed,
             det_per_design = timed / n_cand, replicates = B_grid,
             mc_per_design = 2 * mc_one, mc_search = mc_search,
             mc_se = sqrt(0.1 * 0.9 / B_grid)),
        file.path(data_dir, "supp_runtime.rds"))
mat_cost <- rbind(
  c("Deterministic", "--", "0",
    fmt_time(timed / n_cand), fmt_time(timed)),
  cbind("Monte Carlo",
        formatC(B_grid, format = "d"),
        formatC(sqrt(0.1 * 0.9 / B_grid), format = "f", digits = 4),
        fmt_time(2 * mc_one), fmt_time(mc_search))
)
write_tex_table(
  mat_cost,
  headers = c("Method", "Replicates", "Monte Carlo standard error",
              "Time per design", "Time for the search"),
  aligns = "lrrrr",
  file = file.path(res_dir, "supp_table_runtime.tex"),
  caption = paste("Computational cost of evaluating the design of",
                  "Table~\\ref{tab:montecarlo} deterministically and by",
                  "simulation. The Monte Carlo standard error is that of an",
                  "estimated type I error rate near 0.10 at the stated number of",
                  "replicates, and is zero for the deterministic evaluation, which",
                  "is exact up to the truncation tolerance and floating-point",
                  "precision. Time per design covers both the null and the",
                  "alternative rate. Time for the search covers the",
                  paste0(n_cand, " distinct integer boundaries the grid produces,"),
                  "measured for the deterministic method and projected from the",
                  "per-design cost for the Monte Carlo method. Timings were",
                  "obtained on a single core and are indicative rather than",
                  "exact"),
  label = "tab:runtime")

## (6) Sensitivity of the design selection to the search grid and the selection
## window. The cutoff shape parameter gamma is only required to be positive, so
## the upper end of its grid is a modelling choice. The two-step selection makes
## the selected design insensitive to that choice, which a rule that maximizes
## power over every design meeting the type I error constraint does not.
# Two scenarios are shown. The first is the scenario used elsewhere in this
# supplement, where the selection is insensitive to both choices. The second has
# a heavier dispersion and is the scenario in which the upper limit on gamma
# does bind, so the cost of relaxing it is visible.
sel_scen <- list(c(H0 = 0.8, H1 = 0.4, kappa = 1),
                 c(H0 = 0.6, H1 = 0.3, kappa = 0.5))
gam_caps <- c(1, 2, 3, 5)
win_grid <- c(0.001, 0.002, 0.005)
sel_tab <- do.call(rbind, lapply(sel_scen, function(sc) {
  H0s <- as.numeric(sc["H0"]); H1s <- as.numeric(sc["H1"])
  ks <- as.numeric(sc["kappa"])
  lab <- paste0("$", H0s, "$, $", H1s, "$, $", ks, "$")
  grid_part <- do.call(rbind, lapply(gam_caps, function(gmax) {
    r <- bop2count(H0 = H0s, H1 = H1s, n = n, size = ks, lambda = lam_1d,
                   gamma = seq(0, gmax, by = 0.01))
    fb <- as.integer(unlist(r[1, paste0("f", seq_along(cum_n))]))
    data.frame(scenario = lab, setting = paste0("$\\gamma \\leq ", gmax, "$"),
               gamma = r$gamma[1], boundary = paste(fb, collapse = ", "),
               typeI = r$typeI[1], power = r$power[1], EN = r$EN_H0[1],
               PET = r$PET_H0[1])
  }))
  win_part <- do.call(rbind, lapply(win_grid, function(w) {
    r <- bop2count(H0 = H0s, H1 = H1s, n = n, size = ks, lambda = lam_1d,
                   gamma = gam_1d, t1e_window = w)
    fb <- as.integer(unlist(r[1, paste0("f", seq_along(cum_n))]))
    data.frame(scenario = lab,
               setting = paste0("$\\varepsilon = ", formatC(w, format = "g"), "$"),
               gamma = r$gamma[1], boundary = paste(fb, collapse = ", "),
               typeI = r$typeI[1], power = r$power[1], EN = r$EN_H0[1],
               PET = r$PET_H0[1])
  }))
  rbind(grid_part, win_part)
}))
saveRDS(sel_tab, file.path(data_dir, "supp_selection.rds"))
slab <- sel_tab$scenario
ssame <- c(FALSE, slab[-1] == slab[-length(slab)])
slab[ssame] <- ""
mat_sel <- cbind(slab, sel_tab$setting,
                 formatC(sel_tab$gamma, format = "f", digits = 2),
                 sel_tab$boundary,
                 formatC(sel_tab$typeI, format = "f", digits = 3),
                 formatC(sel_tab$power, format = "f", digits = 3),
                 formatC(sel_tab$EN, format = "f", digits = 2),
                 formatC(sel_tab$PET, format = "f", digits = 3))
write_tex_table(
  mat_sel,
  headers = c("${\\rm H}_0$, ${\\rm H}_1$, $\\kappa$", "Setting", "$\\gamma$",
              "Futility boundary", "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$", "${\\rm PET}_{{\\rm H}_0}$"),
  aligns = "llrlrrrr",
  file = file.path(res_dir, "supp_table_selection.tex"),
  caption = paste("Sensitivity of the selected design to the upper limit on the",
                  "$\\gamma$ search grid and to the width $\\varepsilon$ of the",
                  "type I error window used in the first selection step, with",
                  "cumulative sample sizes 15, 25, 35, 45, and 55 and a target",
                  "one-sided type I error rate of 0.10. The rows varying the",
                  "upper limit use $\\varepsilon = 0.002$ and the rows varying",
                  "$\\varepsilon$ use $\\gamma \\leq 1$. The $\\lambda$ grid has",
                  "101 points on $[0, 1]$ and the $\\gamma$ grid has spacing 0.01"),
  label = "tab:selection")

## (7) Sensitivity to the working prior. The prior enters only through the
## monitoring statistic, and every candidate boundary is calibrated under the
## negative binomial sampling model, so the type I error rate is controlled for
## any prior. This table shows how much the selected design itself moves.
# The prior is varied in two directions. The first three rows move the prior
# mean away from the null rate while holding the prior exposure at one unit. The
# last two hold the mean at the null rate and increase the prior exposure, which
# is what actually competes with the accrued data.
prior_set <- list(
  c(a = H0, b = 1),
  c(a = H1, b = 1),
  c(a = 2 * H0, b = 1),
  c(a = 5 * H0, b = 5),
  c(a = 10 * H0, b = 10)
)
prior_tab <- do.call(rbind, lapply(prior_set, function(ab) {
  av <- as.numeric(ab["a"])
  bv <- as.numeric(ab["b"])
  r <- bop2count(H0 = H0, H1 = H1, n = n, size = 1, a = av, b = bv,
                 lambda = lam_1d, gamma = gam_1d)
  fb <- as.integer(unlist(r[1, paste0("f", seq_along(cum_n))]))
  data.frame(a = av, b = bv, mean = av / bv,
             boundary = paste(fb, collapse = ", "), typeI = r$typeI[1],
             power = r$power[1], EN = r$EN_H0[1])
}))
saveRDS(prior_tab, file.path(data_dir, "supp_prior.rds"))
mat_prior <- cbind(formatC(prior_tab$a, format = "g"),
                   formatC(prior_tab$b, format = "g"),
                   formatC(prior_tab$mean, format = "g"),
                   prior_tab$boundary,
                   formatC(prior_tab$typeI, format = "f", digits = 3),
                   formatC(prior_tab$power, format = "f", digits = 3),
                   formatC(prior_tab$EN, format = "f", digits = 2))
write_tex_table(
  mat_prior,
  headers = c("$a$", "$b$", "$a / b$", "Futility boundary", "Type I error rate",
              "Power", "${\\rm EN}_{{\\rm H}_0}$"),
  aligns = "rrrlrrr",
  file = file.path(res_dir, "supp_table_prior.tex"),
  caption = paste("Sensitivity of the selected design to the working Gamma prior",
                  "on the event rate, at null rate 0.8, alternative rate 0.4, and",
                  "dispersion 1, with cumulative sample sizes 15, 25, 35, 45, and",
                  "55 and a target one-sided type I error rate of 0.10. The prior",
                  "has shape $a$ and rate $b$, so $b$ acts as a prior exposure and",
                  "$a / b$ is the prior mean rate. The first row is the default",
                  "used elsewhere in this article"),
  label = "tab:prior")

## (8) Misspecification of the dropout process. The boundary on the count by
## exposure grid is determined by the cutoff parameters, the analysis schedule,
## and the exposure resolution, and does not involve the dropout law or the
## dropout probability. A design calibrated under one dropout assumption can
## therefore be evaluated under another without recalibration, in the same way
## that a fixed boundary is evaluated across true dispersions in (2).
M_dm <- 8
zeta_design <- 0.2
fit_dm <- bop2count(H0 = H0, H1 = H1, n = nd, size = 1, dropout = zeta_design,
                    dropout_dist = "uniform", M = M_dm, lambda = lam_2d,
                    gamma = gam_2d)
lam_dm <- fit_dm$lambda[1]
gam_dm <- fit_dm$gamma[1]
zeta_true <- c(0.05, 0.2, 0.35)
dm_tab <- do.call(rbind, lapply(c("uniform", "exponential"), function(dd) {
  do.call(rbind, lapply(zeta_true, function(zt) {
    r <- bop2count(H0 = H0, H1 = H1, n = nd, size = 1, dropout = zt,
                   dropout_dist = dd, M = M_dm, lambda = lam_dm,
                   gamma = gam_dm, t1e = 1)
    data.frame(law = dd, zeta = zt, typeI = r$typeI[1], power = r$power[1],
               EN = r$EN_H0[1])
  }))
}))
saveRDS(list(design_law = "uniform", design_zeta = zeta_design, M = M_dm,
             lambda = lam_dm, gamma = gam_dm, oc = dm_tab),
        file.path(data_dir, "supp_dropmis.rds"))
dmlab <- ifelse(dm_tab$law == "uniform", "Uniform", "Exponential")
dmsame <- c(FALSE, dmlab[-1] == dmlab[-length(dmlab)])
dmlab[dmsame] <- ""
assumed <- dm_tab$law == "uniform" & dm_tab$zeta == zeta_design
mat_dm <- cbind(dmlab,
                paste0(formatC(dm_tab$zeta, format = "g"),
                       ifelse(assumed, " (assumed)", "")),
                formatC(dm_tab$typeI, format = "f", digits = 3),
                formatC(dm_tab$power, format = "f", digits = 3),
                formatC(dm_tab$EN, format = "f", digits = 2))
write_tex_table(
  mat_dm,
  headers = c("True dropout law", "True $\\zeta$", "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$"),
  aligns = "llrrr",
  file = file.path(res_dir, "supp_table_dropmis.tex"),
  caption = paste("Operating characteristics of a dropout design calibrated",
                  "under a uniform dropout probability of 0.2 and evaluated",
                  "under other dropout processes without recalibration, at null",
                  "rate 0.8, alternative rate 0.4, dispersion 1, and $M = 8$",
                  "exposure units, with cumulative sample sizes 10, 20, and 30",
                  "and a target one-sided type I error rate of 0.10. $\\zeta$ is",
                  "the probability of dropout before the end of the planned",
                  "follow-up. The row marked assumed reproduces the design",
                  "assumption and is the reference for the remaining rows.",
                  "${\\rm EN}_{{\\rm H}_0}$ is the expected sample size under the",
                  "null hypothesis"),
  label = "tab:dropmis")

## (9) Dropout designs under a common target type I error rate and under a
## fixed cutoff.
## Figure 4 of the main article calibrates each dropout design separately at the
## target 0.10. Without dropout the cumulative count alone determines the
## decision, and the largest type I error rate attainable at or below the target
## falls short of it, whereas the boundary on the count by exposure grid of a
## dropout design can reach the target. Two comparisons address that difference
## in the type I error rate spent. In the first, each dropout design is
## recalibrated with the target set to the type I error rate attained without
## dropout. In the second, the cutoff selected without dropout is held fixed and
## evaluated under each dropout process, so that the cutoff parameters are the
## same and only the accrued exposure differs. The settings are those of Figure 4.
## The separately calibrated designs of Figure 4 are refitted to record the
## cutoff parameters they select. The boundary without dropout does not
## determine the cutoff parameters, so every pair on the grid of Table 1 that
## gives that boundary is also evaluated under each dropout process.
M_dc <- 4
zeta_dc <- c(0.1, 0.2, 0.3, 0.4)
fit_dc0 <- bop2count(H0 = H0, H1 = H1, n = n, size = 1, lambda = lam_2d,
                     gamma = gam_2d)
lam_dc0 <- fit_dc0$lambda[1]
gam_dc0 <- fit_dc0$gamma[1]
t1e_dc0 <- fit_dc0$typeI[1]
oc_cols <- c("lambda", "gamma", "typeI", "power", "EN_H0", "PET_H0")
ref_oc <- as.data.frame(fit_dc0[1, oc_cols])
dc_ref <- rbind(data.frame(comparison = "matched", law = "none", zeta = 0,
                           ref_oc),
                data.frame(comparison = "fixed", law = "none", zeta = 0,
                           ref_oc))
dc_tab <- do.call(rbind, lapply(c("uniform", "exponential"), function(dd) {
  do.call(rbind, lapply(zeta_dc, function(zt) {
    r_mt <- bop2count(H0 = H0, H1 = H1, n = n, size = 1, dropout = zt,
                      dropout_dist = dd, M = M_dc, lambda = lam_2d,
                      gamma = gam_2d, t1e = t1e_dc0)
    r_fx <- bop2count(H0 = H0, H1 = H1, n = n, size = 1, dropout = zt,
                      dropout_dist = dd, M = M_dc, lambda = lam_dc0,
                      gamma = gam_dc0, t1e = 1)
    rbind(data.frame(comparison = "matched", law = dd, zeta = zt,
                     as.data.frame(r_mt[1, oc_cols])),
          data.frame(comparison = "fixed", law = dd, zeta = zt,
                     as.data.frame(r_fx[1, oc_cols])))
  }))
}))
dc_all <- rbind(dc_ref, dc_tab)
rownames(dc_all) <- NULL

# Designs of Figure 4, each selected at the target 0.10 under its own dropout
# process. Without dropout this is the design fit_dc0.
dc_sep <- rbind(
  data.frame(law = "none", zeta = 0, ref_oc),
  do.call(rbind, lapply(c("uniform", "exponential"), function(dd) {
    do.call(rbind, lapply(zeta_dc, function(zt) {
      r_sp <- bop2count(H0 = H0, H1 = H1, n = n, size = 1, dropout = zt,
                        dropout_dist = dd, M = M_dc, lambda = lam_2d,
                        gamma = gam_2d, t1e = alpha)
      data.frame(law = dd, zeta = zt, as.data.frame(r_sp[1, oc_cols]))
    }))
  })))
rownames(dc_sep) <- NULL

# Cutoff pairs on the grid of Table 1 of the main article that give the boundary
# selected without dropout. The boundary is computed from the working posterior
# in the same way as in bop2count_single(), and the computation is checked
# against the boundary returned for the selected design.
f_dc0 <- as.integer(unlist(fit_dc0[1, paste0("f", seq_along(n))]))
cum_dc <- cumsum(n)
y_dc <- 0:200
post_dc <- lapply(cum_dc, function(m) {
  pgamma(H0, shape = H0 + y_dc, rate = 1 + m)
})
bound_dc <- function(lam, gam) {
  vapply(seq_along(n), function(k) {
    idx <- which(post_dc[[k]] < lam * (cum_dc[k] / sum(n)) ^ gam)
    if (length(idx)) min(idx) - 1L else length(y_dc)
  }, integer(1))
}
stopifnot(identical(bound_dc(lam_dc0, gam_dc0), f_dc0))
grid_dc <- expand.grid(lambda = lam_1d, gamma = gam_1d)
same_dc <- vapply(seq_len(nrow(grid_dc)), function(i) {
  identical(bound_dc(grid_dc$lambda[i], grid_dc$gamma[i]), f_dc0)
}, logical(1))
pairs_dc <- grid_dc[same_dc, ]
rownames(pairs_dc) <- NULL
pair_oc <- do.call(rbind, lapply(c("uniform", "exponential"), function(dd) {
  do.call(rbind, lapply(zeta_dc, function(zt) {
    do.call(rbind, lapply(seq_len(nrow(pairs_dc)), function(i) {
      r_pr <- bop2count(H0 = H0, H1 = H1, n = n, size = 1, dropout = zt,
                        dropout_dist = dd, M = M_dc,
                        lambda = pairs_dc$lambda[i],
                        gamma = pairs_dc$gamma[i], t1e = 1)
      data.frame(law = dd, zeta = zt, as.data.frame(r_pr[1, oc_cols]))
    }))
  }))
}))
rownames(pair_oc) <- NULL

saveRDS(list(M = M_dc, lambda0 = lam_dc0, gamma0 = gam_dc0, t1e0 = t1e_dc0,
             oc = dc_all, separate = dc_sep, boundary0 = f_dc0,
             pairs = pairs_dc, pairs_oc = pair_oc),
        file.path(data_dir, "supp_dropmatch.rds"))
dc_mt <- dc_all[dc_all$comparison == "matched", ]
dc_fx <- dc_all[dc_all$comparison == "fixed", ]
stopifnot(identical(dc_mt$law, dc_fx$law), identical(dc_mt$zeta, dc_fx$zeta))
dclab <- unname(c(none = "None", uniform = "Uniform",
                  exponential = "Exponential")[dc_mt$law])
dcsame <- c(FALSE, dclab[-1] == dclab[-length(dclab)])
dclab[dcsame] <- ""
# Every recalibrated design shares one lambda, which the caption states, so the
# table reports the selected gamma only.
lam_mt <- unique(formatC(dc_mt$lambda, format = "f", digits = 2))
stopifnot(length(lam_mt) == 1L)
mat_dc <- cbind(dclab,
                formatC(dc_mt$zeta, format = "g"),
                formatC(dc_mt$gamma, format = "f", digits = 2),
                formatC(dc_mt$typeI, format = "f", digits = 3),
                formatC(dc_mt$power, format = "f", digits = 3),
                formatC(dc_mt$EN_H0, format = "f", digits = 2),
                formatC(dc_fx$typeI, format = "f", digits = 3),
                formatC(dc_fx$power, format = "f", digits = 3),
                formatC(dc_fx$EN_H0, format = "f", digits = 2))
t1e_dc0_txt <- formatC(t1e_dc0, format = "f", digits = 3)
write_tex_table(
  mat_dc,
  headers = c("Dropout law", "$\\zeta$", "$\\gamma$", "Type I error rate",
              "Power", "${\\rm EN}_{{\\rm H}_0}$", "Type I error rate",
              "Power", "${\\rm EN}_{{\\rm H}_0}$"),
  # The wider gap after the zeta column keeps it apart from the gamma column.
  aligns = "lr@{\\hspace{14pt}}rrrrrrr",
  straddle = c(paste0(" & & \\multicolumn{4}{c}{Recalibrated} & ",
                      "\\multicolumn{3}{c}{Fixed cutoff} \\\\"),
               "\\cline{3-6} \\cline{7-9}"),
  file = file.path(res_dir, "supp_table_dropmatch.tex"),
  caption = paste("Operating characteristics of dropout designs under a common",
                  "target type I error rate and under fixed cutoff parameters,",
                  "at null rate 0.8, alternative rate",
                  "0.4, dispersion 1, and $M = 4$ exposure units, with cumulative",
                  "sample sizes 15, 25, 35, 45, and 55. The row without dropout",
                  "is the common-exposure design selected at the target type I",
                  "error rate of 0.10, which attains", paste0(t1e_dc0_txt, "."),
                  "Recalibrated designs are selected by the same two-step rule",
                  "with the target set to the unrounded type I error rate of the",
                  "design without dropout. They all have",
                  paste0("$\\lambda = ", lam_mt, "$"),
                  "and differ in the selected cutoff shape $\\gamma$.",
                  "Fixed cutoff applies the cutoff function selected without",
                  "dropout on the same grid,",
                  paste0("$\\lambda = ", formatC(lam_dc0, format = "f",
                                                 digits = 2), "$"),
                  "and",
                  paste0("$\\gamma = ", formatC(gam_dc0, format = "f",
                                                digits = 2), "$,"),
                  "to each dropout process without recalibration. $\\zeta$",
                  "is the probability of dropout before the end of the planned",
                  "follow-up, and ${\\rm EN}_{{\\rm H}_0}$ is the expected sample",
                  "size under the null hypothesis"),
  label = "tab:dropmatch")

message("Supplementary tables written to ", res_dir, ".")
