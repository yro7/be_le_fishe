# Niveau et puissance du test d'adéquation (Møller, 1976) : figures 9 et 10
source("src/config.R")
source("src/power_law.R")

# 1. Alternatives (hors modèle). Le test ne dépend pas de l'unité de temps : les deux
#    premières sont simulées sur [0, 1]. ----------------------------------------

# Poisson d'intensité c exp(delta t), E[N] = mean_N (Cox & Lewis, 1966)
sim_loglinear <- function(delta, mean_N) {
  v <- runif(rpois(1, mean_N))
  log1p(v * expm1(delta)) / delta
}

# Poisson d'intensité c sur [0, 1/2], puis rho c sur [1/2, 1]
sim_changepoint <- function(rho, mean_N) {
  n <- rpois(1, mean_N)
  ifelse(runif(n) < 1 / (1 + rho), runif(n, 0, 0.5), runif(n, 0.5, 1))
}

# Renouvellement à inter-arrivées de Weibull d'espérance 1, sur [0, T_end]
sim_weibull_renewal <- function(shape, T_end) {
  draw <- function() cumsum(rweibull(ceiling(1.5 * T_end) + 10, shape, 1 / gamma(1 + 1 / shape)))
  times <- draw()
  while (max(times) <= T_end) times <- c(times, max(times) + draw())
  times[times <= T_end]
}

# 2. Monte-Carlo ----------------------------------------------------------------

# Teste M trajectoires : une ligne par trajectoire (n, p-valeurs calibrée et naïve)
simulate_tests <- function(M, T_end, simulate) {
  as.data.frame(t(replicate(M, {
    times <- sim_at_least(3, simulate)
    gof <- gof_power_law(times, T_end)
    c(n = length(times), p_cal = gof$p_value, p_naive = gof$p_value_naive)
  })))
}

# Niveau sous H0, pour plusieurs beta et E[N(T)]
set.seed(CONFIG$gof$seed_level)
h0 <- expand.grid(mean_N = CONFIG$gof$mean_N_values, beta = CONFIG$gof$level_betas)
h0_tests <- do.call(rbind, Map(function(mean_N, beta) {
  T_end <- ALPHA * mean_N^(1 / beta)  # horizon tel que E[N(T)] = mean_N
  tests <- simulate_tests(CONFIG$gof$M_level, T_end,
                          function() sim_power_law_process(ALPHA, beta, T_end))
  data.frame(beta, mean_N, n = tests$n, p_value = c(tests$p_cal, tests$p_naive),
             method = rep(c("Calibrated (Lilliefors MC)", "Naive (Kolmogorov distribution)"),
                          each = nrow(tests)))
}, h0$mean_N, h0$beta))
level_res <- aggregate(cbind(n, reject = 100 * (p_value <= RISK)) ~ method + beta + mean_N,
                       h0_tests, mean)

# Puissance du test calibré contre les trois familles d'alternatives
power_row <- function(family, param, mean_N, T_end, simulate) {
  tests <- simulate_tests(CONFIG$gof$M_power, T_end, simulate)
  data.frame(family, param, mean_N, n = mean(tests$n), reject = 100 * mean(tests$p_cal <= RISK))
}
set.seed(CONFIG$gof$seed_power)
power_res <- data.frame()
for (mean_N in CONFIG$gof$mean_N_values) {
  for (delta in CONFIG$gof$deltas)
    power_res <- rbind(power_res, power_row("Log-linear intensity", paste("delta =", delta), mean_N,
                                            1, function() sim_loglinear(delta, mean_N)))
  for (rho in CONFIG$gof$rhos)
    power_res <- rbind(power_res, power_row("Intensity change at T/2", paste("rho =", rho), mean_N,
                                            1, function() sim_changepoint(rho, mean_N)))
  for (k in CONFIG$gof$shapes)
    power_res <- rbind(power_res, power_row("Weibull renewal", paste("k =", k), mean_N,
                                            mean_N, function() sim_weibull_renewal(k, mean_N)))
}
power_res$family <- factor(power_res$family, levels = unique(power_res$family))

# 3. Figures --------------------------------------------------------------------
method_colors <- unname(PAL[c("good", "bad")])  # calibré, naïf
x_label <- expression("Mean number of observed events " ~ bar(n) ~ " (log scale)")
# Fluctuation Monte-Carlo à 95 % d'un taux de rejet estimé sur M_level réplications
band <- 100 * (RISK + c(-1, 1) * 1.96 * sqrt(RISK * (1 - RISK) / CONFIG$gof$M_level))

p_level <- ggplot(level_res, aes(n, reject, color = method, linetype = paste("beta =", beta),
                                 shape = paste("beta =", beta))) +
  annotate("rect", xmin = min(level_res$n), xmax = max(level_res$n), ymin = band[1], ymax = band[2],
           fill = "grey80", alpha = 0.5) +
  geom_hline(yintercept = 100 * RISK, linetype = "dotted", linewidth = 0.8) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  scale_x_log10() +
  scale_color_manual(values = method_colors) +
  labs(title = sprintf("Empirical level of the test under H0 (nominal %g%%)", 100 * RISK),
       subtitle = sprintf("M = %d replications per point; grey band: 95%% Monte Carlo fluctuation",
                          CONFIG$gof$M_level),
       x = x_label, y = "Rejection rate (%)",
       color = "Calibration", linetype = expression(beta), shape = expression(beta)) +
  theme_report(13) +
  theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))

p_hist <- ggplot(subset(h0_tests, mean_N == CONFIG$gof$mean_N_hist), aes(p_value, fill = method)) +
  geom_histogram(aes(y = after_stat(density)), breaks = seq(0, 1, by = 0.05), color = "white") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ method) +
  scale_fill_manual(values = method_colors, guide = "none") +
  labs(title = sprintf("Distribution of p-values under H0 (E[N(T)] = %g, all beta pooled)",
                       CONFIG$gof$mean_N_hist), x = "p-value", y = "Density") +
  theme_report(13)
save_fig("fig09_niveau_test_adequation.png",
         p_level / p_hist + plot_layout(heights = c(1.3, 1)), 0.95, 4.0)

p_power <- ggplot(power_res, aes(n, reject, color = param)) +
  geom_hline(yintercept = 100 * RISK, linetype = "dotted", linewidth = 0.8) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.2) +
  facet_wrap(~ family, ncol = 3) +
  scale_x_log10() +
  ylim(0, 100) +
  labs(x = x_label, y = "Rejection rate (%)", color = "Parameter") +
  theme_report(13) +
  theme(legend.position = "right")
save_fig("fig10_puissance_test_adequation.png", p_power, 1.00, 2.5)
