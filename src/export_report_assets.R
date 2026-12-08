#!/usr/bin/env Rscript
# ==============================================================================
# Single-source-of-truth pipeline:
#   src/*.R + data/proschan1963.csv
#     -> data/generated/*.csv, pipeline_results.rds
#     -> report/figures/fig00..fig15.png
#     -> report/tables/proschan_gof.tex, proschan_fit.tex
#     -> report/generated/metrics.tex (LaTeX macros synced with prose)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

source("src/config.R")
source("src/power_law.R")
source("src/01_convergences_mle.R")
source("src/02_intervalles_confiance.R")
source("src/03_test_adequation.R")
source("src/04_proschan.R")

dir.create("data/generated", showWarnings = FALSE, recursive = TRUE)
dir.create("report/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("report/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("report/generated", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 0. Model illustration: intensity lambda(t) and cumulative mean Lambda(t)
# ------------------------------------------------------------------------------
betas <- c(0.5, 1, 1.5, 2, 3)
t_grid <- seq(0.005, 2.5, length.out = 500)
df_model <- do.call(rbind, lapply(betas, function(b) data.frame(
  t = t_grid,
  beta = factor(b, levels = betas),
  lambda = b * t_grid^(b - 1),
  Lambda = t_grid^b
)))

p_lambda <- ggplot(df_model, aes(t, lambda, color = beta)) +
  geom_line(linewidth = 0.9) +
  coord_cartesian(ylim = c(0, 6)) +
  labs(
    title = expression("Intensity " ~ lambda(t) == frac(beta, alpha) ~ (t / alpha)^{beta - 1}),
    x = expression(t / alpha), y = expression(lambda(t)), color = expression(beta)
  ) +
  theme_gof()

p_Lambda <- ggplot(df_model, aes(t, Lambda, color = beta)) +
  geom_line(linewidth = 0.9) +
  coord_cartesian(ylim = c(0, 6)) +
  labs(
    title = expression("Cumulative mean " ~ Lambda(t) == (t / alpha)^beta),
    x = expression(t / alpha), y = expression(Lambda(t)), color = expression(beta)
  ) +
  theme_gof()

p_model <- (p_lambda | p_Lambda) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave("report/figures/fig00_plp_model.png", p_model, width = 10, height = 4.2, dpi = 250)

# ------------------------------------------------------------------------------
# 1-4. Execute simulation studies and Proschan empirical analysis
# ------------------------------------------------------------------------------
mle_out      <- run_all_illustrations(save_figs = TRUE, output_dir = "report/figures")
ci_out       <- run_all_ci_validation(save_figs = TRUE, output_dir = "report/figures")
gof_out      <- run_all_gof_validation(save_figs = TRUE, output_dir = "report/figures")
proschan_out <- run_proschan(save_figs = TRUE, output_dir = "report/figures")

# ------------------------------------------------------------------------------
# 5. Export generated datasets (CSV + compact RDS)
# ------------------------------------------------------------------------------
write.csv(mle_out$mc_data,            "data/generated/mle_mc.csv",           row.names = FALSE)
write.csv(ci_out$ci_res$summary,      "data/generated/ci_summary.csv",       row.names = FALSE)
write.csv(gof_out$level_res$summary,  "data/generated/gof_level.csv",        row.names = FALSE)
write.csv(gof_out$power_res$summary,  "data/generated/gof_power.csv",        row.names = FALSE)
write.csv(proschan_out$results,       "data/generated/proschan_results.csv", row.names = FALSE)

saveRDS(
  list(
    config   = CONFIG,
    mle_mc   = mle_out$mc_data,
    ci       = ci_out$ci_res,
    gof      = list(level = gof_out$level_res$summary, power = gof_out$power_res$summary),
    proschan = proschan_out$results
  ),
  "data/generated/pipeline_results.rds"
)

# ------------------------------------------------------------------------------
# 6. Export LaTeX tables for Proschan (1963)
# ------------------------------------------------------------------------------
res <- proschan_out$results

fmt_num <- function(x, digits = 2) {
  ifelse(is.na(x), "--", formatC(x, format = "f", digits = digits))
}
fmt_signed <- function(x, digits = 2) {
  ifelse(is.na(x), "--", sprintf(paste0("%+.", digits, "f"), x))
}
fmt_int <- function(x) {
  ifelse(is.na(x), "--", formatC(round(x), format = "f", digits = 0, big.mark = ","))
}
fmt_ci <- function(lo, hi, digits = 2, is_int = FALSE) {
  ifelse(
    is.na(lo) | is.na(hi),
    "--",
    if (is_int) {
      paste0("[", fmt_int(lo), ", ", fmt_int(hi), "]")
    } else {
      paste0("[", fmt_num(lo, digits), ", ", fmt_num(hi, digits), "]")
    }
  )
}

gof_df <- res[res$status != "untestable", ]
gof_lines <- c(
  "\\begin{tabular}{@{}lccccr@{}}",
  "  \\toprule",
  "  \\textbf{Segment} & $n$ & $m = n - 1$ & $D_m$ & \\textbf{$p$-value} & \\textbf{Decision} \\\\",
  "  \\midrule",
  sprintf(
    "  %s & %d & %d & %s & %s & %s \\\\",
    gof_df$segment, gof_df$n, gof_df$n - 1L,
    fmt_num(gof_df$D, 3), fmt_num(gof_df$p_value, 3), gof_df$status
  ),
  "  \\bottomrule",
  "\\end{tabular}"
)
writeLines(gof_lines, "report/tables/proschan_gof.tex")

fit_lines <- c(
  "\\begin{tabular}{@{}lrrlcccc@{}}",
  "  \\toprule",
  "  \\textbf{Segment} & $n$ & $T_n$ (h) & \\textbf{Status} & $\\hat{\\beta}_T$ & \\textbf{95\\% CI ($\\beta$)} & $\\hat{\\alpha}_T$ (h) & \\textbf{95\\% CI ($\\alpha$, h)} \\\\",
  "  \\midrule",
  sprintf(
    "  %s & %d & %s & %s & %s & %s & %s & %s \\\\",
    res$segment, res$n, fmt_int(res$T_n), res$status,
    fmt_num(res$beta_hat, 2), fmt_ci(res$beta_low, res$beta_up, 2, FALSE),
    fmt_int(res$alpha_hat), fmt_ci(res$alpha_low, res$alpha_up, 0, TRUE)
  ),
  "  \\bottomrule",
  "\\end{tabular}"
)
writeLines(fit_lines, "report/tables/proschan_fit.tex")

# ------------------------------------------------------------------------------
# 7. Export LaTeX metrics macros (report/generated/metrics.tex)
# ------------------------------------------------------------------------------
mc <- mle_out$mc_data
ci_sum <- ci_out$ci_res$summary
ci_smp <- ci_out$ci_res$samples
gof_lvl <- gof_out$level_res$summary
gof_pvl <- gof_out$level_res$pvalues
gof_pwr <- gof_out$power_res$summary

alpha_true <- CONFIG$model$alpha_true
beta_true  <- CONFIG$model$beta_true

skew_fn <- function(x) {
  m <- mean(x)
  s <- sd(x)
  mean(((x - m) / s)^3)
}

mc_t <- function(T_val) mc[mc$T_val == T_val, ]
ci_t <- function(T_val) ci_sum[ci_sum$T_val == T_val, ]
pw_v <- function(fam, par, mn) {
  sub <- gof_pwr[gof_pwr$family == fam & gof_pwr$param == par & gof_pwr$mean_N == mn, ]
  100 * sub$reject_cal[1]
}

mc10  <- mc_t(10)
mc25  <- mc_t(25)
mc60  <- mc_t(60)
mc150 <- mc_t(150)

z_alpha_vars <- vapply(CONFIG$mle$T_values, function(tv) var(mc_t(tv)$z_alpha), numeric(1))

# Segments sample misses at T = CONFIG$ci$T_segments over first CONFIG$ci$n_segments reps
seg_df <- ci_smp[ci_smp$T_val == CONFIG$ci$T_segments, ]
seg_df <- seg_df[order(seg_df$rep), ][seq_len(CONFIG$ci$n_segments), ]

# Naive p-values above 0.9 at mean_N_hist
naive_p_hist <- gof_pvl[
  gof_pvl$mean_N == CONFIG$gof$mean_N_hist &
    gof_pvl$method == "Naive (Kolmogorov distribution)",
  "p_value"
]

# Proschan derived metrics
kept_df <- res[res$status == "kept", ]
n_testable <- sum(res$status != "untestable")
n_kept     <- nrow(kept_df)
n_kept_hpp <- sum(kept_df$beta_low <= 1 & kept_df$beta_up >= 1, na.rm = TRUE)
rej_row    <- res[res$status == "rejected", ][1, ]
row_7912   <- res[res$segment == "7912", ][1, ]
row_7913   <- res[res$segment == "7913", ][1, ]
row_8044   <- res[res$segment == "8044", ][1, ]

# Power values for increasing alternatives
inc_40  <- c(pw_v("Log-linear intensity", "delta = 2", 40),
             pw_v("Log-linear intensity", "delta = 4", 40),
             pw_v("Intensity change at T/2", "rho = 4", 40))
inc_150 <- c(pw_v("Log-linear intensity", "delta = 2", 150),
             pw_v("Log-linear intensity", "delta = 4", 150),
             pw_v("Intensity change at T/2", "rho = 4", 150))

metrics <- c(
  # Model & simulation config
  ValAlphaTrue          = formatC(alpha_true, format = "fg"),
  ValBetaTrue           = formatC(beta_true, format = "fg"),
  ValMleM               = fmt_int(CONFIG$mle$M),
  ValGofMLevel          = fmt_int(CONFIG$gof$M_level),
  ValGofMPower          = fmt_int(CONFIG$gof$M_power),
  ValGofB               = fmt_int(CONFIG$gof$B),
  # Expected counts
  ValMeanNThree         = fmt_int((3   / alpha_true)^beta_true),
  ValMeanNFive          = fmt_int((5   / alpha_true)^beta_true),
  ValMeanNTen           = fmt_int((10  / alpha_true)^beta_true),
  ValMeanNTwentyFive    = fmt_int((25  / alpha_true)^beta_true),
  ValMeanNForty         = fmt_int((40  / alpha_true)^beta_true),
  ValMeanNSixty         = fmt_int((60  / alpha_true)^beta_true),
  ValMeanNHundredFifty  = fmt_int((150 / alpha_true)^beta_true),
  # Section 4.1: MLE convergence & bias
  ValZbetaMeanTen       = fmt_num(mean(mc10$z_beta), 2),
  ValZbetaSdTen         = fmt_num(sd(mc10$z_beta), 2),
  ValZbetaMeanMax       = fmt_num(mean(mc150$z_beta), 2),
  ValZbetaSdMax         = fmt_num(sd(mc150$z_beta), 2),
  ValZalphaSkewTen      = fmt_num(skew_fn(mc10$z_alpha), 2),
  ValZalphaSkewMax      = fmt_num(skew_fn(mc150$z_alpha), 2),
  ValZalphaVarMin       = fmt_num(min(z_alpha_vars), 2),
  ValZalphaVarMax       = fmt_num(max(z_alpha_vars), 2),
  ValZalphaNaiveVarTen        = fmt_num(var(mc10$z_alpha_naive), 2),
  ValZalphaNaiveVarTwentyFive = fmt_num(var(mc25$z_alpha_naive), 2),
  ValZalphaNaiveVarSixty      = fmt_num(var(mc60$z_alpha_naive), 2),
  ValZalphaNaiveVarMax        = fmt_num(var(mc150$z_alpha_naive), 2),
  ValLogTSqTen          = fmt_num(log(10)^2, 2),
  ValLogTSqTwentyFive   = fmt_num(log(25)^2, 2),
  ValLogTSqSixty        = fmt_num(log(60)^2, 2),
  ValLogTSqMax          = fmt_num(log(150)^2, 2),
  ValCorrLogMax         = fmt_signed(cor(mc150$z_alpha_log, mc150$y_beta), 3),
  ValCorrLinMax         = fmt_signed(cor(mc150$z_alpha, mc150$z_beta), 3),
  ValBiasRawTen         = fmt_signed(100 * mean((mc10$beta_hat - beta_true) / beta_true), 1),
  ValBiasRawTenAbs      = fmt_num(100 * mean((mc10$beta_hat - beta_true) / beta_true), 1),
  ValBiasUnbTen         = fmt_signed(100 * mean((mc10$beta_tilde - beta_true) / beta_true), 1),
  # Section 4.2: Confidence intervals
  ValCovBetaExactMin    = fmt_num(100 * min(ci_sum$coverage_beta_exact), 1),
  ValCovBetaExactMax    = fmt_num(100 * max(ci_sum$coverage_beta_exact), 1),
  ValCovBetaExactThree  = fmt_num(100 * ci_t(3)$coverage_beta_exact, 1),
  ValCovBetaAsympThree  = fmt_num(100 * ci_t(3)$coverage_beta_asymp, 1),
  ValCovBetaAsympFive   = fmt_num(100 * ci_t(5)$coverage_beta_asymp, 1),
  ValCiSegExactMisses   = as.character(sum(!seg_df$be_cov)),
  ValCiSegAsympMisses   = as.character(sum(!seg_df$ba_cov)),
  ValCovAlphaLogMin     = fmt_num(100 * min(ci_sum$coverage_alpha_log), 1),
  ValCovAlphaLogMax     = fmt_num(100 * max(ci_sum$coverage_alpha_log), 1),
  ValCovAlphaLinThree   = fmt_num(100 * ci_t(3)$coverage_alpha_lin, 1),
  ValCovAlphaLinFive    = fmt_num(100 * ci_t(5)$coverage_alpha_lin, 1),
  ValCovAlphaLinTen     = fmt_num(100 * ci_t(10)$coverage_alpha_lin, 1),
  ValNegAlphaLinThree   = fmt_num(100 * ci_t(3)$prop_negative_alpha_lin, 1),
  ValNegAlphaLinFive    = fmt_num(100 * ci_t(5)$prop_negative_alpha_lin, 1),
  ValWidthAlphaLogMax   = fmt_num(ci_t(150)$width_alpha_log, 3),
  ValWidthBetaExactMax  = fmt_num(ci_t(150)$width_beta_exact, 3),
  # Section 4.3: Goodness-of-fit level & power
  ValGofNConfigs        = as.character(nrow(gof_lvl)),
  ValGofNaiveMaxRej     = fmt_num(100 * max(gof_lvl$reject_naive), 1),
  ValGofNaivePAboveNine = fmt_num(100 * mean(naive_p_hist > 0.9), 0),
  ValGofCalMinRej       = fmt_num(100 * min(gof_lvl$reject_cal), 1),
  ValGofCalMaxRej       = fmt_num(100 * max(gof_lvl$reject_cal), 1),
  ValPowDecLLForty      = fmt_num(pw_v("Log-linear intensity", "delta = -3", 40), 0),
  ValPowDecStepForty    = fmt_num(pw_v("Intensity change at T/2", "rho = 0.25", 40), 0),
  ValPowIncMinForty     = fmt_num(min(inc_40), 0),
  ValPowIncMaxForty     = fmt_num(max(inc_40), 0),
  ValPowIncMinMax       = fmt_num(min(inc_150), 0),
  ValPowIncMaxMax       = fmt_num(max(inc_150), 0),
  ValPowWeibHalfMax     = fmt_num(pw_v("Weibull renewal", "k = 0.5", 150), 0),
  # Section 4.4 & 5: Proschan (1963)
  ValProschanNSeg       = as.character(nrow(res)),
  ValProschanNTestable  = as.character(n_testable),
  ValProschanNKept      = as.character(n_kept),
  ValProschanNKeptHpp   = as.character(n_kept_hpp),
  ValProschanNPaths     = format(CONFIG$proschan$n_paths, big.mark = ","),
  ValProschanExpFP      = fmt_num((1 - CONFIG$conf_level) * n_testable, 2),
  ValProschanRejN       = as.character(rej_row$n),
  ValProschanRejM       = as.character(rej_row$n - 1L),
  ValProschanRejD       = fmt_num(rej_row$D, 3),
  ValProschanRejP       = fmt_num(rej_row$p_value, 3),
  ValProschanKeptPMin   = fmt_num(min(kept_df$p_value), 3),
  ValProschanKeptPMax   = fmt_num(max(kept_df$p_value), 3),
  ValProschanPBorder    = fmt_num(row_7912$p_value, 3),
  ValProschanPGood      = fmt_num(row_7913$p_value, 3),
  ValProschanBetaA      = fmt_num(row_7912$beta_hat, 2),
  ValProschanBetaACi    = fmt_ci(row_7912$beta_low, row_7912$beta_up, 2, FALSE),
  ValProschanBetaB      = fmt_num(row_8044$beta_hat, 2),
  ValProschanBetaBCi    = fmt_ci(row_8044$beta_low, row_8044$beta_up, 2, FALSE),
  ValProschanAlphaMin   = fmt_int(min(kept_df$alpha_hat)),
  ValProschanAlphaMax   = fmt_int(max(kept_df$alpha_hat))
)

metric_lines <- c(
  "% ============================================================================",
  "% AUTO-GENERATED by src/export_report_assets.R -- DO NOT EDIT MANUALLY",
  "% ============================================================================",
  sprintf("\\newcommand{\\%s}{%s}", names(metrics), unname(metrics))
)
writeLines(metric_lines, "report/generated/metrics.tex")

cat("\nPipeline export completed:\n")
cat("  - data/generated/*.csv & pipeline_results.rds\n")
cat("  - report/figures/fig00..fig15.png\n")
cat("  - report/tables/proschan_gof.tex & proschan_fit.tex\n")
cat("  - report/generated/metrics.tex (", length(metrics), " macros)\n", sep = "")
