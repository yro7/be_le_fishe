# Lance les analyses (figures), puis exporte la table Boeing et les chiffres cités dans le rapport.
for (dir in c("figures", "tables", "generated"))
  dir.create(file.path("report", dir), showWarnings = FALSE, recursive = TRUE)

source("src/01_convergences_mle.R")       # mc
source("src/02_intervalles_confiance.R")  # ci_res
source("src/03_test_adequation.R")        # level_res, power_res
source("src/04_proschan.R")               # res, kept

num <- function(x, digits = 2) ifelse(is.na(x), "--", formatC(x, format = "f", digits = digits, big.mark = ","))
signed <- function(x, digits) sprintf("%+.*f", digits, x)
interval <- function(low, up, digits = 2) {
  ifelse(is.na(low), "--", paste0("[", num(low, digits), ", ", num(up, digits), "]"))
}

# Table Boeing ----------------------------------------------------------------------
writeLines(c(
  "\\begin{tabular}{@{}lrrcclcccc@{}}",
  "  \\toprule",
  "  \\textbf{Segment} & $n$ & $T_n$ (h) & $D_{n-1}$ & \\textbf{$p$-value} & \\textbf{Status} & $\\widehat{\\beta}$ & \\textbf{95\\% CI ($\\beta$)} & $\\widehat{\\alpha}$ (h) & \\textbf{95\\% CI ($\\alpha$, h)} \\\\",
  "  \\midrule",
  sprintf("  %s & %d & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
          res$segment, res$n, num(res$T_n, 0), num(res$D, 3), num(res$p_value, 3), res$status,
          num(res$beta_hat), interval(res$beta_low, res$beta_up),
          num(res$alpha_hat, 0), interval(res$alpha_low, res$alpha_up, 0)),
  "  \\bottomrule",
  "\\end{tabular}"
), "report/tables/proschan_results.tex")

# Chiffres cités dans le texte : une macro LaTeX \Val... chacun -----------------------
mc10 <- mc[mc$T_end == 10, ]
mc150 <- mc[mc$T_end == 150, ]
var_alpha <- tapply(mc$z_alpha, mc$T_end, var)
skewness <- function(x) mean(((x - mean(x)) / sd(x))^3)
mean_count <- function(T_end) num((T_end / ALPHA)^BETA, 0)
ci <- function(column, method, T_end = ci_res$T_end) {
  ci_res[ci_res$method == method & ci_res$T_end %in% T_end, column]
}
reject <- split(level_res$reject, level_res$method)
power <- function(param, mean_N) power_res$reject[power_res$param %in% param & power_res$mean_N == mean_N]
increasing <- c("delta = 2", "delta = 4", "rho = 4")
segment <- function(name) res[res$segment == name, ]
rejected <- res[res$status == "rejected", ]
n_testable <- sum(res$status != "untestable")

metrics <- c(
  # Paramètres des simulations
  ValAlphaTrue = ALPHA, ValBetaTrue = BETA,
  ValMleM = num(CONFIG$mle$M, 0), ValGofB = num(CONFIG$gof$B, 0),
  ValGofMLevel = num(CONFIG$gof$M_level, 0), ValGofMPower = num(CONFIG$gof$M_power, 0),
  ValMeanNThree = mean_count(3), ValMeanNTwentyFive = mean_count(25),
  ValMeanNHundredFifty = mean_count(150),
  # Convergence et biais du MLE
  ValZbetaMeanTen = num(mean(mc10$z_beta)), ValZbetaSdTen = num(sd(mc10$z_beta)),
  ValZalphaSkewTen = num(skewness(mc10$z_alpha)), ValZalphaSkewMax = num(skewness(mc150$z_alpha)),
  ValZalphaVarMin = num(min(var_alpha)), ValZalphaVarMax = num(max(var_alpha)),
  ValZalphaNaiveVarMax = num(var(mc150$z_alpha_naive)),
  ValCorrLogMax = signed(cor(mc150$z_alpha_log, mc150$y_beta), 3),
  ValCorrLinMax = signed(cor(mc150$z_alpha, mc150$z_beta), 3),
  ValBiasRawTen = signed(100 * (mean(mc10$beta_hat) / BETA - 1), 1),
  ValBiasUnbTen = signed(100 * (mean(mc10$beta_tilde) / BETA - 1), 1),
  # Intervalles de confiance
  ValCovBetaExactMin = num(min(ci("coverage", "beta_exact")), 1),
  ValCovBetaExactMax = num(max(ci("coverage", "beta_exact")), 1),
  ValCovAlphaLogMin = num(min(ci("coverage", "alpha_log")), 1),
  ValCovAlphaLogMax = num(max(ci("coverage", "alpha_log")), 1),
  ValCovAlphaLinFive = num(ci("coverage", "alpha_lin", 5), 1),
  ValWidthAlphaLogMax = num(ci("width", "alpha_log", 150), 3),
  ValWidthBetaExactMax = num(ci("width", "beta_exact", 150), 3),
  # Test d'adéquation
  ValGofNConfigs = nrow(h0),
  ValGofCalMinRej = num(min(reject[[1]]), 1), ValGofCalMaxRej = num(max(reject[[1]]), 1),
  ValGofNaiveMaxRej = num(max(reject[[2]]), 1),
  ValPowDecLLForty = num(power("delta = -3", 40), 0),
  ValPowDecStepForty = num(power("rho = 0.25", 40), 0),
  ValPowIncMinForty = num(min(power(increasing, 40)), 0),
  ValPowIncMaxForty = num(max(power(increasing, 40)), 0),
  ValPowIncMinMax = num(min(power(increasing, 150)), 0),
  ValPowIncMaxMax = num(max(power(increasing, 150)), 0),
  ValPowWeibHalfMax = num(power("k = 0.5", 150), 0),
  # Boeing 720
  ValProschanNSeg = nrow(res), ValProschanNTestable = n_testable,
  ValProschanNKept = nrow(kept),
  ValProschanNKeptHpp = sum(kept$beta_low <= 1 & kept$beta_up >= 1),
  ValProschanNPaths = num(CONFIG$proschan$n_paths, 0),
  ValProschanExpFP = num(RISK * n_testable),
  ValProschanRejN = rejected$n, ValProschanRejP = num(rejected$p_value, 3),
  ValProschanBetaA = num(segment("7912")$beta_hat),
  ValProschanBetaACi = interval(segment("7912")$beta_low, segment("7912")$beta_up),
  ValProschanBetaB = num(segment("8044")$beta_hat),
  ValProschanBetaBCi = interval(segment("8044")$beta_low, segment("8044")$beta_up),
  ValProschanAlphaMin = num(min(kept$alpha_hat), 0), ValProschanAlphaMax = num(max(kept$alpha_hat), 0)
)
writeLines(c("% AUTO-GENERATED by src/export_report_assets.R -- DO NOT EDIT MANUALLY",
             sprintf("\\newcommand{\\%s}{%s}", names(metrics), metrics)),
           "report/generated/metrics.tex")
