# Builds the manuscript exhibits (five figures and four tables) from the data
# written by data_generate.R. Run from the package root. Figures are written as
# .eps and .pdf and tables as .tex to inst/scripts/results.

library(ggplot2)

data_dir <- file.path("inst", "scripts", "data")
res_dir <- file.path("inst", "scripts", "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

pal <- c("#1B9E77", "#D95F02")

theme_ms <- theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        legend.key.width = unit(2, "cm"),
        legend.title = element_text(size = rel(1)),
        legend.text = element_text(size = rel(1)))

save_fig <- function(plot, name, width = 7, height = 5) {
  ggsave(file.path(res_dir, paste0(name, ".pdf")), plot, width = width,
         height = height, device = cairo_pdf)
  ggsave(file.path(res_dir, paste0(name, ".eps")), plot, width = width,
         height = height, device = cairo_ps)
}

write_tex_table <- function(mat, headers, aligns, file, caption, label,
                            straddle = NULL) {
  con <- file(file, "w")
  on.exit(close(con))
  # Captions are assembled from wrapped fragments, so the terminating period is
  # added here to keep it consistent across tables.
  caption <- sub("[.[:space:]]*$", "", caption)
  writeLines("\\begin{table}[htbp]", con)
  writeLines("\\centering", con)
  # The article body is double spaced, which a table of more than a dozen rows
  # cannot absorb. Tables are set single spaced, as they are in the supplement.
  # The change is scoped to the float and reverts at the end of it.
  writeLines("\\spacingset{1}", con)
  writeLines(paste0("\\caption{", caption, ".}"), con)
  writeLines(paste0("\\label{", label, "}"), con)
  writeLines("\\vspace{0.6em}", con)
  # The wider tables overrun the text block at the body font size and default
  # column padding. Both settings are scoped to the table environment.
  writeLines("\\small", con)
  writeLines("\\setlength{\\tabcolsep}{4pt}", con)
  writeLines(paste0("\\begin{tabular}{", aligns, "}"), con)
  writeLines("\\hline", con)
  # A straddle heading keeps a repeated word out of several column heads, which
  # is what stops the widest table from overrunning the text block.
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

## Figure 1. Common-exposure design illustration.
fig1_df <- readRDS(file.path(data_dir, "fig1_boundary.rds"))
fig1_df <- subset(fig1_df, kappa == 1)
fig1_df$series <- factor(fig1_df$series,
                         levels = c("Futility boundary", "Mean count, H0",
                                    "Mean count, H1"))
fig1_labs <- expression("Futility boundary",
                        paste("Mean count, ", plain(H)[0]),
                        paste("Mean count, ", plain(H)[1]))
fig1 <- ggplot(fig1_df, aes(m, value, color = series, linetype = series,
                            shape = series)) +
  geom_step(data = subset(fig1_df, series == "Futility boundary"),
            direction = "hv", linewidth = 0.9) +
  geom_line(data = subset(fig1_df, series != "Futility boundary"),
            linewidth = 0.8) +
  geom_point(size = 2) +
  scale_color_manual(values = c("#D95F02", "#1B9E77", "#7570B3"),
                     labels = fig1_labs) +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash"),
                        labels = fig1_labs) +
  scale_shape_manual(values = c(16, 17, 15), labels = fig1_labs) +
  labs(x = "Number of enrolled participants",
       y = expression("Cumulative event count  " * Y)) +
  theme_ms + theme(legend.title = element_blank())
save_fig(fig1, "fig1_single_boundary")

## Figure 2. Power and expected sample size against the dispersion, by scenario.
d2 <- readRDS(file.path(data_dir, "dispersion_oc.rds"))
d2$frac <- factor(round(d2$H1 / d2$H0, 3))
d2$h0lab <- paste0("plain(H)[0] == ", d2$H0)
d2_long <- rbind(
  data.frame(size = d2$size, frac = d2$frac, h0lab = d2$h0lab,
             metric = "Power", value = d2$power),
  data.frame(size = d2$size, frac = d2$frac, h0lab = d2$h0lab,
             metric = "Expected sample size", value = d2$EN_H0)
)
d2_long$metric <- factor(d2_long$metric,
                         levels = c("Power", "Expected sample size"))
eff_name <- expression(paste("Effect size (", plain(H)[1], "/", plain(H)[0], ")"))
fig2 <- ggplot(d2_long, aes(size, value, color = frac, linetype = frac,
                            shape = frac)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_grid(metric ~ h0lab, scales = "free_y",
             labeller = labeller(h0lab = label_parsed)) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 5, 100)) +
  scale_color_manual(values = pal, name = eff_name) +
  scale_linetype_manual(values = c("solid", "dashed"), name = eff_name) +
  scale_shape_manual(values = c(16, 17), name = eff_name) +
  labs(x = expression("Dispersion  " * kappa), y = NULL) +
  theme_ms
save_fig(fig2, "fig2_dispersion_oc")

## Figure 3. Type I error under dispersion misspecification.
d3 <- readRDS(file.path(data_dir, "misspec.rds"))
d3$nomlab <- factor(d3$nominal)
d3$truelab <- factor(d3$true)
fig3 <- ggplot(d3, aes(truelab, nomlab, fill = typeI)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = formatC(typeI, format = "f", digits = 3)),
            size = 3, color = "black") +
  scale_fill_gradient2(low = "#1B9E77", mid = "#FFFFBF", high = "#D95F02",
                       midpoint = 0.10, name = NULL) +
  labs(x = expression("True dispersion  " * kappa),
       y = expression("Nominal dispersion  " * kappa)) +
  coord_cartesian(expand = FALSE) +
  theme_ms
save_fig(fig3, "fig3_misspec_heatmap", width = 7, height = 3.5)

## Figure 4. Type I error, power and expected sample size against the dropout
## proportion, under the two dropout laws.
d4 <- readRDS(file.path(data_dir, "dropout_oc.rds"))
d4$law <- factor(ifelse(d4$law == "uniform", "Uniform", "Exponential"),
                 levels = c("Uniform", "Exponential"))
d4_long <- rbind(
  data.frame(law = d4$law, dropout = d4$dropout, metric = "Type I error rate",
             value = d4$typeI),
  data.frame(law = d4$law, dropout = d4$dropout, metric = "Power",
             value = d4$power),
  data.frame(law = d4$law, dropout = d4$dropout, metric = "Expected sample size",
             value = d4$EN_H0)
)
d4_long$metric <- factor(d4_long$metric,
                         levels = c("Type I error rate", "Power",
                                    "Expected sample size"))
# The two-step selection uses nearly the whole error budget at every dropout
# level, so the type I panel would otherwise autoscale to a range of about
# 0.002 and make a flat result look like variation. The blank layer widens that
# panel and the dashed line marks the target.
d4_range <- data.frame(metric = factor("Type I error rate",
                                       levels = levels(d4_long$metric)),
                       dropout = d4$dropout[1], law = d4$law[1],
                       value = c(0.085, 0.105))
d4_target <- data.frame(metric = factor("Type I error rate",
                                        levels = levels(d4_long$metric)),
                        value = 0.10)
fig4 <- ggplot(d4_long, aes(dropout, value, color = law, linetype = law,
                            shape = law)) +
  geom_hline(data = d4_target, aes(yintercept = value), inherit.aes = FALSE,
             linetype = "dotted", linewidth = 0.5, color = "grey40") +
  geom_blank(data = d4_range) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_color_manual(values = pal, name = "Dropout distribution") +
  scale_linetype_manual(values = c("solid", "dashed"), name = "Dropout distribution") +
  scale_shape_manual(values = c(16, 17), name = "Dropout distribution") +
  labs(x = "Dropout proportion", y = NULL) +
  theme_ms
save_fig(fig4, "fig4_dropout_oc", width = 7, height = 4)

## Figure 5. Exposure-adaptive futility boundary against the boundary obtained
## by evaluating the same cutoff at the planned full exposure, which is the
## boundary that would be applied if the shortfall in exposure were ignored. It
## is not the boundary of a design recalibrated under complete follow-up, which
## could select different cutoff parameters. At the planned full exposure the
## two coincide by construction, so the vertical gap at lower realized exposure
## is exactly the set of interim outcomes on which the two rules disagree.
d5 <- readRDS(file.path(data_dir, "region.rds"))
d5 <- subset(d5, !is.na(boundary))
d5$looklab <- factor(paste0("m = ", d5$m),
                     levels = paste0("m = ", sort(unique(d5$m))))
adapt_lab <- "Using realized exposure"
plan_lab <- "Assuming planned exposure"
d5$series <- adapt_lab
d5_ref <- do.call(rbind, lapply(split(d5, d5$looklab), function(z) {
  data.frame(looklab = z$looklab[1],
             exposure = range(z$exposure),
             boundary = z$boundary[which.max(z$exposure)],
             series = plan_lab)
}))
d5_plot <- rbind(d5[, c("looklab", "exposure", "boundary", "series")], d5_ref)
d5_plot$series <- factor(d5_plot$series, levels = c(adapt_lab, plan_lab))
fig5 <- ggplot(d5_plot, aes(exposure, boundary, color = series,
                            linetype = series)) +
  geom_step(data = subset(d5_plot, series == adapt_lab), direction = "hv",
            linewidth = 0.8) +
  geom_line(data = subset(d5_plot, series == plan_lab), linewidth = 0.7) +
  facet_wrap(~ looklab, scales = "free") +
  scale_color_manual(values = stats::setNames(pal, c(adapt_lab, plan_lab)),
                     name = NULL) +
  scale_linetype_manual(values = stats::setNames(c("solid", "dashed"),
                                                 c(adapt_lab, plan_lab)),
                        name = NULL) +
  labs(x = expression("Realized cumulative exposure  " * T),
       y = expression("Futility count boundary  " * Y)) +
  theme_ms
save_fig(fig5, "fig5_exposure_region", width = 7, height = 5)

## Table 1. Representative operating characteristics.
tr <- readRDS(file.path(data_dir, "table_rep.rds"))
mat2 <- cbind(
  formatC(tr$H0, format = "g"), formatC(tr$H1, format = "g"),
  formatC(tr$size, format = "g"),
  formatC(tr$lambda, format = "f", digits = 2),
  formatC(tr$gamma, format = "f", digits = 2),
  formatC(tr$typeI, format = "f", digits = 3),
  formatC(tr$power, format = "f", digits = 3),
  formatC(tr$EN_H0, format = "f", digits = 2),
  formatC(tr$EN_H1, format = "f", digits = 2),
  formatC(tr$PET_H0, format = "f", digits = 3),
  formatC(tr$PET_H1, format = "f", digits = 3)
)
n2 <- nrow(tr)
same_h0 <- c(FALSE, tr$H0[-1] == tr$H0[-n2])
same_h1 <- c(FALSE, tr$H1[-1] == tr$H1[-n2])
mat2[same_h0, 1] <- ""
mat2[same_h0 & same_h1, 2] <- ""
headers2 <- c("${\\rm H}_0$", "${\\rm H}_1$", "$\\kappa$", "$\\lambda$",
              "$\\gamma$", "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$", "${\\rm EN}_{{\\rm H}_1}$",
              "${\\rm PET}_{{\\rm H}_0}$", "${\\rm PET}_{{\\rm H}_1}$")
write_tex_table(
  mat2, headers2, aligns = paste(rep("r", 11), collapse = ""),
  file = file.path(res_dir, "table1_representative.tex"),
  caption = paste("Representative selected common-exposure designs across two",
                  "null",
                  "rates, two effect sizes, and three dispersions, with",
                  "cumulative sample sizes 15, 25, 35, 45, and 55, an exposure of",
                  "one unit per patient, and a target one-sided type I error rate",
                  "of 0.10. ${\\rm H}_0$ and ${\\rm H}_1$ are the null and",
                  "alternative event rates per unit of exposure, $\\kappa$ is the",
                  "negative binomial dispersion, and $\\lambda$ and $\\gamma$ are",
                  "the parameters of the futility cutoff",
                  "$C_f(m) = \\lambda (m / N)^{\\gamma}$.",
                  "${\\rm EN}_{{\\rm H}_0}$ and ${\\rm EN}_{{\\rm H}_1}$ are the",
                  "expected sample size under the null and the alternative, and",
                  "${\\rm PET}_{{\\rm H}_0}$ and ${\\rm PET}_{{\\rm H}_1}$ are",
                  "the probability of early termination under the null and the",
                  "alternative"),
  label = "tab:representative")

## Table 2. Comparator designs. The futility boundary is set out in one column
## per analysis, so that each analysis is aligned across the designs, and the
## fixed-sample design, which has no interim analysis, shows a dash at the first
## four.
tc <- readRDS(file.path(data_dir, "table_comp.rds"))
fb3 <- do.call(rbind, strsplit(tc$boundary, ", ", fixed = TRUE))
n_look3 <- ncol(fb3)
mat3 <- cbind(
  formatC(tc$H0, format = "g"),
  formatC(tc$size, format = "g"),
  tc$design,
  fb3,
  formatC(tc$typeI, format = "f", digits = 3),
  formatC(tc$power, format = "f", digits = 3),
  formatC(tc$EN_H0, format = "f", digits = 2),
  formatC(tc$EN_H1, format = "f", digits = 2)
)
n3 <- nrow(tc)
same_h0c <- c(FALSE, tc$H0[-1] == tc$H0[-n3])
same_kc <- c(FALSE, tc$size[-1] == tc$size[-n3])
mat3[same_h0c, 1] <- ""
mat3[same_h0c & same_kc, 2] <- ""
headers3 <- c("${\\rm H}_0$", "$\\kappa$", "Design",
              as.character(seq_len(n_look3)), "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$", "${\\rm EN}_{{\\rm H}_1}$")
straddle3 <- c(paste0(" & & & \\multicolumn{", n_look3,
                      "}{c}{Futility boundary} & & & & \\\\"),
               paste0("\\cline{4-", 3 + n_look3, "}"))
write_tex_table(
  mat3, headers3,
  aligns = paste0("rrl", paste(rep("r", n_look3 + 4), collapse = "")),
  straddle = straddle3,
  file = file.path(res_dir, "table2_comparator.tex"),
  caption = paste("Comparator designs across two null rates and three",
                  "dispersions, with the alternative rate equal to half the null",
                  "rate, cumulative sample sizes 15, 25, 35, 45, and 55, and an",
                  "exposure of one unit per patient. ${\\rm H}_0$ is the null",
                  "event rate per unit of exposure and $\\kappa$ is the negative",
                  "binomial dispersion. Every design is calibrated to a target",
                  "one-sided type I error rate of 0.10 under the same negative",
                  "binomial sampling model and selected by the same two-step",
                  "rule, and Section~S11 of the supplementary material specifies",
                  "each comparator. At analyses 1 to 4 the trial stops for",
                  "futility when the cumulative count is at or above the futility",
                  "boundary. At analysis 5 the null hypothesis is rejected when",
                  "the cumulative count is below it. The fixed-sample design",
                  "analyzes only at the maximum sample size, so it has no interim",
                  "boundary, shown as a dash, and always enrolls 55 patients.",
                  "${\\rm EN}_{{\\rm H}_0}$ and ${\\rm EN}_{{\\rm H}_1}$ are the",
                  "expected sample size under the null and the alternative"),
  label = "tab:comparator")

## Table 3. Dispersion protection strategies.
tp <- readRDS(file.path(data_dir, "table_prot.rds"))
mat4 <- cbind(
  tp$strategy,
  formatC(tp$lambda, format = "f", digits = 2),
  formatC(tp$gamma, format = "f", digits = 2),
  formatC(tp$typeI_nom, format = "f", digits = 3),
  formatC(tp$typeI_avg, format = "f", digits = 3),
  formatC(tp$typeI_worst, format = "f", digits = 3),
  formatC(tp$power, format = "f", digits = 3)
)
headers4 <- c("Strategy", "$\\lambda$", "$\\gamma$", "Nominal", "Prior-averaged",
              "Worst-case", "Power")
straddle4 <- c(" & & & \\multicolumn{3}{c}{Type I error rate} & \\\\",
               "\\cline{4-6}")
write_tex_table(
  mat4, headers4, aligns = paste0("l", paste(rep("r", 6), collapse = "")),
  straddle = straddle4,
  file = file.path(res_dir, "table3_protection.tex"),
  caption = paste("Dispersion calibration strategies over the plausible",
                  "dispersion set 0.5, 0.75, 1, 1.5, and 2, at null rate 0.8,",
                  "alternative rate 0.4, cumulative sample sizes 15, 25, 35, 45,",
                  "and 55, and a target one-sided type I error rate of 0.10.",
                  "Nominal constrains the type I error rate at dispersion 1,",
                  "Smallest constrains it at dispersion 0.5, Range-wise constrains",
                  "the maximum over the set, and Prior average constrains the",
                  "average weighted by the lognormal density on the set with",
                  "median 1 and log standard deviation 0.5, normalized over the",
                  "five values. Nominal type I error rate is evaluated at",
                  "dispersion 1, prior-averaged type I error rate is the",
                  "lognormal-weighted average over the set, and worst-case type I",
                  "error rate is the maximum over the set, so each strategy is",
                  "constrained on one of these three columns. Power is evaluated at",
                  "dispersion 1. In these scenarios the range-wise strategy",
                  "coincides with calibration at the smallest dispersion"),
  label = "tab:protection")

## Table 4. Acquired hemophilia A example.
tex <- readRDS(file.path(data_dir, "table_example.rds"))
mat5 <- cbind(
  tex$endpoint,
  formatC(tex$H0, format = "g"),
  formatC(tex$H1, format = "g"),
  formatC(tex$size, format = "g"),
  formatC(tex$M, format = "g"),
  formatC(tex$dropout, format = "g"),
  formatC(tex$lambda, format = "f", digits = 2),
  formatC(tex$gamma, format = "f", digits = 2),
  formatC(tex$typeI, format = "f", digits = 3),
  formatC(tex$power, format = "f", digits = 3),
  formatC(tex$EN_H0, format = "f", digits = 2),
  formatC(tex$EN_H1, format = "f", digits = 2)
)
headers5 <- c("Endpoint", "${\\rm H}_0$", "${\\rm H}_1$", "$\\kappa$", "$M$",
              "$\\zeta$", "$\\lambda$", "$\\gamma$", "Type I error rate", "Power",
              "${\\rm EN}_{{\\rm H}_0}$", "${\\rm EN}_{{\\rm H}_1}$")
write_tex_table(
  mat5, headers5, aligns = paste0("l", paste(rep("r", 11), collapse = "")),
  file = file.path(res_dir, "table4_example.tex"),
  caption = paste("Selected single-group phase II design for a proof-of-concept",
                  "trial in acquired hemophilia A, following the GTH-AHA-EMI",
                  "study, with cumulative sample sizes 12, 24, 36, and 48 and a",
                  "target one-sided type I error rate of 0.10. The endpoint is the",
                  "number of clinically relevant bleeds per patient over a",
                  "twelve-week prophylaxis window, with rates expressed per",
                  "patient-week. ${\\rm H}_0$ and ${\\rm H}_1$ are the null and",
                  "alternative rates, $\\kappa$ is the negative binomial",
                  "dispersion, $M$ is the number of discrete exposure units the",
                  "follow-up is divided into, $\\zeta$ is the probability that a",
                  "patient drops out before completing the planned follow-up under",
                  "an exponential dropout law, and $\\lambda$ and $\\gamma$ are the",
                  "parameters of the futility cutoff",
                  "$C_f(m) = \\lambda (m / N)^{\\gamma}$.",
                  "${\\rm EN}_{{\\rm H}_0}$ and ${\\rm EN}_{{\\rm H}_1}$ are the",
                  "expected sample size under the null and the alternative"),
  label = "tab:example")

message("Figures and tables written to ", res_dir, ".")
