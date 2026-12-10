# Convergences du MLE (CT97, prop. 3.7, 3.11 et 3.12) : figures 0 à 5
source("src/config.R")
source("src/power_law.R")

# Fig. 0 : intensité et moyenne cumulée du modèle -------------------------------
betas <- c(0.5, 1, 1.5, 2, 3)
model <- expand.grid(t = seq(0.005, 2.5, length.out = 500), beta = betas)
plot_model <- function(y, title, ylab) {
  ggplot(model, aes(t, {{ y }}, color = factor(beta))) +
    geom_line(linewidth = 0.9) +
    coord_cartesian(ylim = c(0, 6)) +
    labs(title = title, x = expression(t / alpha), y = ylab, color = expression(beta))
}
p <- plot_model(beta * t^(beta - 1), expression(lambda(t)),
                title = expression("Intensity " ~ lambda(t) == frac(beta, alpha) ~ (t / alpha)^{beta - 1})) +
  plot_model(t^beta, expression(Lambda(t)),
             title = expression("Cumulative mean " ~ Lambda(t) == (t / alpha)^beta)) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig("fig00_plp_model.png", p, 0.80, 2.0)

# Fig. 1 : convergence p.s. le long de trajectoires (prop. 3.7) -----------------
paths <- do.call(rbind, lapply(seq_len(CONFIG$mle$path_n), function(i) {
  set.seed(CONFIG$mle$path_seed + i)
  times <- sim_power_law_process(ALPHA, BETA, CONFIG$mle$path_T)
  horizon <- seq(max(times[3], CONFIG$mle$path_T / 100), CONFIG$mle$path_T, length.out = 400)
  est <- sapply(horizon, function(t) unlist(mle_power_law(times[times <= t], t)))
  data.frame(path = paste("Trajectory", i), horizon, t(est))
}))
plot_paths <- function(estimate, truth, symbol) {
  ggplot(paths, aes(horizon, {{ estimate }}, color = path)) +
    geom_line(alpha = 0.85, linewidth = 0.7) +
    geom_hline(yintercept = truth, linetype = "dashed", linewidth = 0.8) +
    scale_color_manual(values = unname(PAL[c("data", "alt", "other")])) +
    labs(title = bquote("Almost sure convergence of " ~ hat(.(symbol))(t)),
         x = "Observation horizon t", y = bquote(hat(.(symbol))(t)), color = "Trajectory")
}
p <- plot_paths(beta_hat, BETA, quote(beta)) / plot_paths(alpha_hat, ALPHA, quote(alpha)) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig("fig01_convergence_ps.png", p, 0.75, 2.8)

# Monte-Carlo : M estimations par horizon T -------------------------------------
set.seed(CONFIG$mle$seed)
mc <- do.call(rbind, lapply(CONFIG$mle$T_values, function(T_end) {
  est <- replicate(CONFIG$mle$M, {
    times <- sim_at_least(2, function() sim_power_law_process(ALPHA, BETA, T_end))
    unlist(mle_power_law(times, T_end))
  })
  data.frame(T_end, label = sprintf("T = %g (E[N] ~ %.0f)", T_end, (T_end / ALPHA)^BETA), t(est))
}))
mc <- transform(mc,
  label = factor(label, levels = unique(label)),
  z_beta = sqrt(n) * (beta_hat / BETA - 1),
  y_beta = sqrt(n) * (BETA / beta_hat - 1),
  z_alpha = sqrt(n) / log(T_end) * (alpha_hat / ALPHA - 1),
  z_alpha_log = sqrt(n) / log(T_end) * log(alpha_hat / ALPHA),
  z_alpha_naive = sqrt(n) * (alpha_hat / ALPHA - 1)
)

# Fig. 2 et 3 : normalité asymptotique (prop. 3.11 et 3.12) ---------------------
plot_density <- function(z, title, xlab) {
  ggplot(mc, aes({{ z }})) +
    geom_histogram(aes(y = after_stat(density)), bins = 35, fill = PAL["data"],
                   color = "white", alpha = 0.65) +
    stat_function(fun = dnorm, linewidth = 0.9) +
    facet_wrap(~ label, scales = "free_y", nrow = 2) +
    xlim(-4, 4) +
    labs(title = title, x = xlab, y = "Density")
}
p_qq <- ggplot(mc, aes(sample = z_beta)) +
  stat_qq(color = PAL["data"], alpha = 0.35, size = 0.8) +
  stat_qq_line(linewidth = 0.8) +
  facet_wrap(~ label, nrow = 2) +
  labs(title = expression("Gaussian QQ-plot of " ~ Z[beta]),
       x = "Theoretical quantiles N(0, 1)", y = "Empirical quantiles")
p <- plot_density(
  z_beta, xlab = expression(Z[beta]),
  title = expression("Empirical density of " ~ Z[beta] == sqrt(N(t)) * (frac(hat(beta), beta) - 1))
) / p_qq
save_fig("fig02_normalite_beta.png", p, 0.80, 3.7)

variances <- aggregate(cbind(z_alpha, z_alpha_naive) ~ T_end, mc, var)
variances <- data.frame(
  T_end = variances$T_end, variance = c(variances$z_alpha, variances$z_alpha_naive),
  norm = rep(c("With log(T) divisor", "Without log(T) divisor"), each = nrow(variances))
)
p_var <- ggplot(variances, aes(T_end, variance, color = norm, linetype = norm)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_hline(yintercept = 1, linetype = "dotted", linewidth = 0.7) +
  scale_color_manual(values = unname(PAL[c("good", "bad")])) +
  labs(title = "Empirical variance vs observation horizon T", x = "Observation horizon T",
       y = "Empirical variance", color = "Normalisation", linetype = "Normalisation")
p <- plot_density(
  z_alpha, xlab = expression(Z[alpha]),
  title = expression("Empirical density of " ~ Z[alpha] == frac(sqrt(N(t)), log(t)) * (frac(hat(alpha), alpha) - 1))
) / p_var
save_fig("fig03_normalite_alpha_vitesse_log.png", p, 0.80, 3.7)

# Fig. 4 : dégénérescence de la loi jointe (prop. 3.11) -------------------------
mc_last <- mc[mc$T_end == max(mc$T_end), ]
plot_joint <- function(x, y, slope, title, xlab, ylab) {
  ggplot(mc_last, aes({{ x }}, {{ y }})) +
    geom_point(alpha = 0.35, color = PAL["data"], size = 1.2) +
    geom_abline(slope = slope, linewidth = 1) +
    xlim(-3.5, 3.5) + ylim(-3.5, 3.5) +
    labs(title = title, x = xlab, y = ylab)
}
p <- plot_joint(
  z_alpha_log, y_beta, -1,
  expression("Form (3.a): " ~ paste("(", Z[alpha]^log, ", ", Y[beta], ")")),
  expression(Z[alpha]^log == frac(sqrt(N), log(T)) * log(hat(alpha)/alpha)),
  expression(Y[beta] == sqrt(N) * (frac(beta, hat(beta)) - 1))
) + plot_joint(
  z_alpha, z_beta, 1,
  expression("Form (3.b): " ~ paste("(", Z[alpha], ", ", Z[beta], ")")),
  expression(Z[alpha] == frac(sqrt(N), log(T)) * (frac(hat(alpha), alpha) - 1)),
  expression(Z[beta] == sqrt(N) * (frac(hat(beta), beta) - 1))
)
save_fig("fig04_degenerescence_conjointe.png", p, 0.80, 2.4)

# Fig. 5 : biais de beta_hat à taille finie -------------------------------------
bias <- aggregate(cbind(n, beta_hat, beta_tilde) ~ T_end, mc, mean)
bias <- data.frame(
  n = bias$n, estimator = rep(c("hat", "theo", "tilde"), each = nrow(bias)),
  percent = 100 * c(bias$beta_hat / BETA - 1, 1 / (bias$n - 1), bias$beta_tilde / BETA - 1)
)
labels <- c(expression("Raw MLE " ~ hat(beta)), "Theoretical curve 1 / (n - 1)",
            expression("Unbiased estimator " ~ tilde(beta)))
p <- ggplot(bias, aes(n, percent, color = estimator, linetype = estimator)) +
  geom_line(linewidth = 1) +
  geom_point(data = subset(bias, estimator != "theo"), size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_linetype_manual(values = c("solid", "dotted", "solid"), labels = labels) +
  scale_color_manual(values = unname(PAL[c("bad", "ref", "good")]), labels = labels) +
  labs(x = expression("Mean number of observed events " ~ E(N(T))),
       y = "Mean relative bias (%)", color = "Estimator", linetype = "Estimator")
save_fig("fig05_biais_beta_taille_finie.png", p, 0.70, 2.1)
