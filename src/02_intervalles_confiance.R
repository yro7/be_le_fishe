# Couverture et largeur des IC (CT97, cor. 3.6 et 3.13) : figures 6 et 7
source("src/config.R")
source("src/power_law.R")

# Monte-Carlo : M trajectoires par horizon T, quatre IC par trajectoire
set.seed(CONFIG$ci$seed)
ci_res <- do.call(rbind, lapply(CONFIG$ci$T_values, function(T_end) {
  ci <- replicate(CONFIG$ci$M, {
    times <- sim_at_least(2, function() sim_power_law_process(ALPHA, BETA, T_end))
    confint_power_law(mle_power_law(times, T_end), T_end)
  })  # tableau méthode x borne x réplication
  low <- ci[, 1, ]
  up <- ci[, 2, ]
  truth <- c(BETA, BETA, ALPHA, ALPHA)  # une valeur par méthode (ligne de low et up)
  data.frame(T_end, mean_N = (T_end / ALPHA)^BETA, method = rownames(ci),
             coverage = 100 * rowMeans(low <= truth & truth <= up),
             width = rowMeans(up - low))
}))

# Couverture (haut) et largeur moyenne (bas) d'une bonne et d'une mauvaise méthode
plot_ci <- function(symbol, good, good_label, bad, bad_label, y_min) {
  labels <- c(good_label, bad_label)
  df <- ci_res[ci_res$method %in% c(good, bad), ]
  df$method <- factor(df$method, c(good, bad))
  base <- ggplot(df, aes(mean_N, color = method, linetype = method)) +
    scale_color_manual(values = unname(PAL[c("good", "bad")]), labels = labels) +
    scale_linetype_manual(values = c("solid", "dashed"), labels = labels) +
    labs(x = expression("Mean number of events " ~ E(N(T))), color = "Method", linetype = "Method")
  p_cov <- base +
    geom_line(aes(y = coverage), linewidth = 1) +
    geom_point(aes(y = coverage), size = 2.5) +
    geom_hline(yintercept = 100 * (1 - RISK), linetype = "dotted", linewidth = 0.8) +
    ylim(y_min, 100) +
    labs(title = bquote("Empirical coverage rate for " ~ .(symbol) ~ " (nominal " * .(100 * (1 - RISK)) * "%)"),
         y = "Empirical coverage (%)")
  p_width <- base +
    geom_line(aes(y = width), linewidth = 1) +
    geom_point(aes(y = width), size = 2.5) +
    labs(title = bquote("Mean width of the confidence interval for " ~ .(symbol)), y = "Mean width")
  p_cov / p_width + plot_layout(guides = "collect") & theme(legend.position = "bottom")
}
save_fig("fig06_couverture_largeur_beta.png", width_frac = 0.75, height_in = 2.9, plot_ci(
  quote(beta), "beta_exact", "Exact (chi-squared)", "beta_asymp", "Asymptotic (Gaussian)", 75))
save_fig("fig07_couverture_largeur_alpha.png", width_frac = 0.75, height_in = 2.9, plot_ci(
  quote(alpha), "alpha_log", "Log-exponential form", "alpha_lin", "Linear form", 80))
