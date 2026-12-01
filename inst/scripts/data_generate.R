# Generates the operating-characteristic data used by the manuscript figures and
# tables. Run from the package root. Results are written as .rds files to
# inst/scripts/data.

library(bop2count)

data_dir <- file.path("inst", "scripts", "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

n_plan <- c(15, 10, 10, 10, 10)
N_plan <- sum(n_plan)
# Both cutoff parameters are searched on [0, 1]. The upper limit on gamma keeps
# the cutoff at least proportional to the information fraction, so that interim
# monitoring retains its benefit. Section (6) of supp_analysis.R reports what
# relaxing that limit costs.
lam_1d <- seq(0, 1, length.out = 101)
gam_1d <- seq(0, 1, length.out = 101)
lam_2d <- seq(0, 1, length.out = 26)
gam_2d <- seq(0, 1, length.out = 26)
alpha <- 0.10
t1e_win <- 0.002

# Evaluates the operating characteristics of a single design with a fixed cutoff
# pair, keeping it regardless of its type I error rate.
oc_fixed <- function(H0, H1, n, size, lam, gam, offset = 1) {
  r <- bop2count(H0 = H0, H1 = H1, n = n, size = size, offset = offset,
                 lambda = lam, gamma = gam, t1e = 1)
  r[1, ]
}

# Two-step design selection of Zhou et al. (2017), applied to a set of candidate
# designs summarized by a type I error vector and a power vector. Step 2 retains
# the designs whose type I error rate is closest to and not higher than the
# target, and step 3 takes the greatest power within that set. This mirrors
# select_bop2_design() in the package and is used where the candidates are
# ranked by an operating characteristic the package does not compute, such as
# the worst case over a dispersion set.
pick_zhou <- function(typeI_vec, power_vec, alpha, window) {
  feas <- which(!is.na(typeI_vec) & typeI_vec <= alpha)
  if (length(feas) == 0) return(NA_integer_)
  t_max <- max(typeI_vec[feas])
  cand <- feas[typeI_vec[feas] >= t_max - window]
  cand[which.max(power_vec[cand])]
}

# Single-look fixed-sample negative binomial design at the maximum sample size,
# calibrated to the target type I error rate under the lower alternative.
fixed_sample_nb <- function(H0, H1, N, kappa, offset, alpha) {
  size0 <- N * kappa
  mu0 <- N * H0 * offset
  mu1 <- N * H1 * offset
  ymax <- qnbinom(1 - 1e-10, size = size0, mu = max(mu0, mu1)) + 20L
  ys <- 0:ymax
  cdf0 <- pnbinom(ys, size = size0, mu = mu0)
  feasible <- which(cdf0 <= alpha)
  cstar <- if (length(feasible)) max(ys[feasible]) else -1L
  typeI <- if (cstar >= 0) pnbinom(cstar, size = size0, mu = mu0) else 0
  power <- if (cstar >= 0) pnbinom(cstar, size = size0, mu = mu1) else 0
  list(cstar = cstar, typeI = typeI, power = power, EN = N)
}

# Truncated discrete convolution of two count distributions.
conv_trunc <- function(u, v, Ymax) {
  out <- numeric(Ymax + 1L)
  for (i in seq_along(u)) {
    ui <- u[i]
    if (ui == 0) next
    jmax <- min(length(v), Ymax + 2L - i)
    if (jmax < 1L) next
    out[i:(i + jmax - 1L)] <- out[i:(i + jmax - 1L)] + ui * v[seq_len(jmax)]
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

# Predictive-probability count boundaries (Lee and Liu 2008). The final analysis
# declares success when the working posterior probability of activity clears a
# cutoff, and each interim stops for futility when the predictive probability of
# a successful final analysis falls below a threshold. The predictive
# distribution of the remaining count is the negative binomial posterior
# predictive under the working Poisson-Gamma model. Returns the integer boundary
# vector for every pair of thresholds.
pp_boundaries <- function(n, phi, a, b, offset, thetaT_grid, thetaL_grid, Ymax) {
  cum_n <- cumsum(n)
  N <- sum(n)
  L <- length(n)
  TL <- N * offset
  yv <- 0:Ymax
  piL <- pgamma(phi, shape = a + yv, rate = b + TL)
  bset <- vector("list", 0)
  for (tT in thetaT_grid) {
    idxbL <- which(piL < tT)
    bL <- if (length(idxbL)) min(idxbL) - 1L else Ymax + 1L
    ppmat <- matrix(0, L - 1L, Ymax + 1L)
    for (ell in seq_len(L - 1L)) {
      Tell <- cum_n[ell] * offset
      Delta <- TL - Tell
      for (y in 0:Ymax) {
        need <- bL - y - 1L
        if (need < 0) next
        mu <- (a + y) * Delta / (b + Tell)
        ppmat[ell, y + 1L] <- pnbinom(need, size = a + y, mu = mu)
      }
    }
    for (tL in thetaL_grid) {
      g <- integer(L)
      for (ell in seq_len(L - 1L)) {
        idx <- which(ppmat[ell, ] < tL)
        g[ell] <- if (length(idx)) min(idx) - 1L else Ymax + 1L
      }
      g[L] <- bL
      bset[[length(bset) + 1L]] <- g
    }
  }
  bset
}

# Scenario grid used for faceting: two null rates and two effect sizes.
scen <- expand.grid(H0 = c(0.6, 0.8), frac = c(0.5, 0.625))
scen$H1 <- scen$H0 * scen$frac

## Figure 1. Common-exposure boundary and expected cumulative counts at dispersion 1.
fig1_df <- do.call(rbind, lapply(c(1, 4), function(k) {
  r <- bop2count(H0 = 0.8, H1 = 0.4, n = n_plan, size = k,
                 lambda = lam_1d, gamma = gam_1d)
  d <- attr(r, "bop2count_design")
  cum <- d$cum_n
  K <- length(cum)
  fb <- as.integer(unlist(r[1, paste0("f", seq_len(K))]))
  rbind(
    data.frame(kappa = k, m = cum, value = fb, series = "Futility boundary"),
    data.frame(kappa = k, m = cum, value = cum * d$H0 * d$offset,
               series = "Mean count, H0"),
    data.frame(kappa = k, m = cum, value = cum * d$H1 * d$offset,
               series = "Mean count, H1")
  )
}))
saveRDS(fig1_df, file.path(data_dir, "fig1_boundary.rds"))

## Figure 2. Power and expected sample size against the dispersion, per scenario.
size_grid <- c(0.25, 0.5, 1, 2, 5, 100)
dispersion_oc <- do.call(rbind, lapply(seq_len(nrow(scen)), function(i) {
  do.call(rbind, lapply(size_grid, function(s) {
    r <- bop2count(H0 = scen$H0[i], H1 = scen$H1[i], n = n_plan, size = s,
                   lambda = lam_1d, gamma = gam_1d)
    data.frame(H0 = scen$H0[i], H1 = scen$H1[i], size = s,
               power = r$power[1], EN_H0 = r$EN_H0[1])
  }))
}))
saveRDS(dispersion_oc, file.path(data_dir, "dispersion_oc.rds"))

## Figure 3. Dispersion misspecification. A boundary is calibrated at each
## nominal dispersion, then reused and evaluated across a range of true
## dispersions.
nominal_grid <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5)
true_grid <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5)
misspec <- do.call(rbind, lapply(nominal_grid, function(kn) {
  fit <- bop2count(H0 = 0.8, H1 = 0.4, n = n_plan, size = kn,
                   lambda = lam_1d, gamma = gam_1d)
  lam <- fit$lambda[1]
  gam <- fit$gamma[1]
  do.call(rbind, lapply(true_grid, function(kt) {
    r <- oc_fixed(0.8, 0.4, n_plan, kt, lam, gam)
    data.frame(nominal = kn, true = kt, typeI = r$typeI, power = r$power,
               EN_H0 = r$EN_H0)
  }))
}))
saveRDS(misspec, file.path(data_dir, "misspec.rds"))

## Figure 4. Type I error, power and expected sample size against the dropout
## proportion, under the uniform and the exponential dropout laws.
dropout_grid <- c(0, 0.1, 0.2, 0.3, 0.4)
dropout_oc <- do.call(rbind, lapply(c("uniform", "exponential"), function(dd) {
  do.call(rbind, lapply(dropout_grid, function(dp) {
    r <- bop2count(H0 = 0.8, H1 = 0.4, n = n_plan, size = 1, dropout = dp,
                   dropout_dist = dd, M = 4, lambda = lam_2d, gamma = gam_2d)
    data.frame(law = dd, dropout = dp, typeI = r$typeI[1], power = r$power[1],
               EN_H0 = r$EN_H0[1])
  }))
}))
saveRDS(dropout_oc, file.path(data_dir, "dropout_oc.rds"))

## Figure 5. Exposure-adaptive futility boundary. For a dropout design the
## futility count boundary is a function of the realized exposure at each look.
## The design is the acquired hemophilia A application of Section 4.
n_aha <- c(12, 12, 12, 12)
reg_fit <- bop2count(H0 = 0.15, H1 = 0.05, n = n_aha, size = 0.5, offset = 12,
                     dropout = 0.15, dropout_dist = "exponential", M = 12,
                     lambda = lam_2d, gamma = gam_2d)
dreg <- attr(reg_fit, "bop2count_design")
lam_r <- reg_fit$lambda[1]
gam_r <- reg_fit$gamma[1]
cumr <- dreg$cum_n
Nr <- sum(dreg$n)
region <- do.call(rbind, lapply(seq_along(cumr), function(k) {
  Umax <- cumr[k] * dreg$M
  thr <- lam_r * (cumr[k] / Nr) ^ gam_r
  bnd <- vapply(0:Umax, function(u) {
    Tk <- dreg$b + dreg$delta * u
    ymax <- as.integer(qnbinom(1 - 1e-8, size = cumr[k] * dreg$size,
                               mu = cumr[k] * dreg$H0 * dreg$offset)) + 10L
    p <- pgamma(dreg$phi, shape = dreg$a + (0:ymax), rate = Tk)
    idx <- which(p < thr)
    if (length(idx) == 0) return(NA_real_)
    min(idx) - 1
  }, numeric(1))
  data.frame(look = k, m = cumr[k], exposure = (0:Umax) * dreg$delta,
             boundary = bnd)
}))
saveRDS(region, file.path(data_dir, "region.rds"))

## Table 1. Representative operating characteristics across null rates, effect
## sizes and dispersions.
rep_grid <- expand.grid(H0 = c(0.6, 0.8), frac = c(0.5, 0.625), size = c(0.5, 1, 2))
rep_grid$H1 <- rep_grid$H0 * rep_grid$frac
table_rep <- do.call(rbind, lapply(seq_len(nrow(rep_grid)), function(i) {
  r <- bop2count(H0 = rep_grid$H0[i], H1 = rep_grid$H1[i], n = n_plan,
                 size = rep_grid$size[i], lambda = lam_1d, gamma = gam_1d)
  data.frame(H0 = rep_grid$H0[i], H1 = rep_grid$H1[i], size = rep_grid$size[i],
             lambda = r$lambda[1], gamma = r$gamma[1], typeI = r$typeI[1],
             power = r$power[1], EN_H0 = r$EN_H0[1], EN_H1 = r$EN_H1[1],
             PET_H0 = r$PET_H0[1], PET_H1 = r$PET_H1[1])
}))
table_rep <- table_rep[order(table_rep$H0, table_rep$H1, table_rep$size), ]
saveRDS(table_rep, file.path(data_dir, "table_rep.rds"))

## Table 2. Comparator designs across two null rates and three dispersions. The
## proposed sample-size-dependent design, a predictive-probability design, a
## constant posterior cutoff, and a single-look fixed-sample design at the same
## maximum sample size. The alternative rate is half the null rate throughout.
Ymax_c <- 250L
thetaT_grid <- seq(0.5, 0.99, length.out = 30)
thetaL_grid <- seq(0.02, 0.5, length.out = 30)
Kc <- length(n_plan)
fmt_fb <- function(v) paste(ifelse(is.na(v), "--", v), collapse = ", ")
comp_grid <- expand.grid(size = c(0.5, 1, 2), H0 = c(0.6, 0.8))
comp_grid <- comp_grid[order(comp_grid$H0, comp_grid$size), ]
table_comp <- do.call(rbind, lapply(seq_len(nrow(comp_grid)), function(i) {
  H0c <- comp_grid$H0[i]
  H1c <- H0c / 2
  kc <- comp_grid$size[i]
  bop <- bop2count(H0 = H0c, H1 = H1c, n = n_plan, size = kc,
                   lambda = lam_1d, gamma = gam_1d)
  cst <- bop2count(H0 = H0c, H1 = H1c, n = n_plan, size = kc,
                   lambda = lam_1d, gamma = 0)
  fx <- fixed_sample_nb(H0c, H1c, N_plan, kc, 1, alpha)
  # Predictive-probability design, calibrated over its two thresholds under the
  # same working prior and evaluated by the exact fixed-boundary engine.
  pp_bnd <- pp_boundaries(n_plan, H0c, H0c, 1, 1, thetaT_grid, thetaL_grid,
                          Ymax_c)
  pp_uq <- pp_bnd[!duplicated(vapply(pp_bnd, paste, character(1),
                                     collapse = ","))]
  pp_oc <- t(vapply(pp_uq, function(fb) {
    o0 <- oc_boundary(fb, H0c, n_plan, kc, 1, Ymax_c)
    o1 <- oc_boundary(fb, H1c, n_plan, kc, 1, Ymax_c)
    c(typeI = unname(o0["typeI"]), power = unname(o1["typeI"]),
      EN_H0 = unname(o0["en"]), EN_H1 = unname(o1["en"]))
  }, c(typeI = 0, power = 0, EN_H0 = 0, EN_H1 = 0)))
  # Every comparator is calibrated by the same two-step rule as the proposed
  # design, so all four are compared at a common type I error budget.
  pp_best <- pick_zhou(pp_oc[, "typeI"], pp_oc[, "power"], alpha, t1e_win)
  # The integer boundary is reported for each design. The proposed and the
  # predictive-probability rules can select the same boundary once both are
  # calibrated at a common type I error budget, in which case their rows
  # coincide, and showing the boundary makes that explicit rather than
  # surprising.
  bop_fb <- as.integer(unlist(bop[1, paste0("f", seq_len(Kc))]))
  cst_fb <- as.integer(unlist(cst[1, paste0("f", seq_len(Kc))]))
  pp_fb <- pp_uq[[pp_best]]
  fx_fb <- c(rep(NA_integer_, Kc - 1L), fx$cstar + 1L)
  data.frame(
    H0 = H0c, size = kc,
    design = c("Proposed", "Predictive probability", "Constant cutoff",
               "Fixed sample"),
    boundary = c(fmt_fb(bop_fb), fmt_fb(pp_fb), fmt_fb(cst_fb), fmt_fb(fx_fb)),
    typeI = c(bop$typeI[1], pp_oc[pp_best, "typeI"], cst$typeI[1], fx$typeI),
    power = c(bop$power[1], pp_oc[pp_best, "power"], cst$power[1], fx$power),
    EN_H0 = c(bop$EN_H0[1], pp_oc[pp_best, "EN_H0"], cst$EN_H0[1], fx$EN),
    EN_H1 = c(bop$EN_H1[1], pp_oc[pp_best, "EN_H1"], cst$EN_H1[1], fx$EN))
}))
rownames(table_comp) <- NULL
saveRDS(table_comp, file.path(data_dir, "table_comp.rds"))

## Table 3. Dispersion protection strategies. A clinically plausible dispersion
## set is fixed. Nominal calibrates at dispersion 1, smallest calibrates at the
## least dispersion, range-wise constrains the worst-case type I error over the set,
## and prior average weights the set by a lognormal design-stage prior.
K_set <- c(0.5, 0.75, 1, 1.5, 2)
# The single count engine returns one row per distinct integer boundary. The
# boundary depends on the cutoff pair through the working posterior only, not on
# the dispersion, so the candidate set is the same across the dispersion set and
# the operating characteristics are matched by the cutoff pair.
base <- bop2count(H0 = 0.8, H1 = 0.4, n = n_plan, size = 1,
                  lambda = lam_1d, gamma = gam_1d, t1e = 1)
keys <- paste(base$lambda, base$gamma)
ncand <- nrow(base)
prot_typeI <- matrix(NA_real_, ncand, length(K_set))
prot_power <- matrix(NA_real_, ncand, length(K_set))
for (j in seq_along(K_set)) {
  rj <- bop2count(H0 = 0.8, H1 = 0.4, n = n_plan, size = K_set[j],
                  lambda = lam_1d, gamma = gam_1d, t1e = 1)
  ord <- match(keys, paste(rj$lambda, rj$gamma))
  prot_typeI[, j] <- rj$typeI[ord]
  prot_power[, j] <- rj$power[ord]
}
w_prior <- dlnorm(K_set, meanlog = log(1), sdlog = 0.5)
w_prior <- w_prior / sum(w_prior)
idx1 <- which.min(abs(K_set - 1))
idxs <- which.min(K_set)
worst_typeI <- apply(prot_typeI, 1, max)
avg_typeI <- as.numeric(prot_typeI %*% w_prior)
avg_power <- as.numeric(prot_power %*% w_prior)
# Each strategy applies the same two-step rule, differing only in which type I
# error rate is constrained and which power is maximized.
sel <- list(
  Nominal = pick_zhou(prot_typeI[, idx1], prot_power[, idx1], alpha, t1e_win),
  Smallest = pick_zhou(prot_typeI[, idxs], prot_power[, idxs], alpha, t1e_win),
  `Range-wise` = pick_zhou(worst_typeI, prot_power[, idx1], alpha, t1e_win),
  `Prior average` = pick_zhou(avg_typeI, avg_power, alpha, t1e_win)
)
table_prot <- do.call(rbind, lapply(names(sel), function(nm) {
  i <- sel[[nm]]
  if (is.na(i)) {
    return(data.frame(strategy = nm, lambda = NA, gamma = NA,
                      typeI_nom = NA, typeI_avg = NA, typeI_worst = NA,
                      power = NA))
  }
  # The prior-averaged type I error rate is the quantity the prior-average
  # strategy constrains, so it is reported alongside the nominal and worst-case
  # values that the other strategies constrain.
  data.frame(strategy = nm, lambda = base$lambda[i], gamma = base$gamma[i],
             typeI_nom = prot_typeI[i, idx1], typeI_avg = avg_typeI[i],
             typeI_worst = worst_typeI[i], power = prot_power[i, idx1])
}))
saveRDS(table_prot, file.path(data_dir, "table_prot.rds"))

## Table 4. Acquired hemophilia A example. Number of clinically relevant bleeds
## per patient over a twelve-week prophylaxis window, exposure discretized at the
## weekly resolution (M = 12), rates per patient-week. The design is the one used
## for Figure 5, so it is reused here.
table_example <- data.frame(
  endpoint = "Bleeds", H0 = 0.15, H1 = 0.05, size = 0.5, M = 12, dropout = 0.15,
  lambda = reg_fit$lambda[1], gamma = reg_fit$gamma[1], typeI = reg_fit$typeI[1],
  power = reg_fit$power[1], EN_H0 = reg_fit$EN_H0[1], EN_H1 = reg_fit$EN_H1[1]
)
saveRDS(table_example, file.path(data_dir, "table_example.rds"))

message("Data generation complete. Files written to ", data_dir, ".")
