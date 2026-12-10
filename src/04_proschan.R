# Pannes de climatisation des Boeing 720 (Proschan, 1963) : figures 13 à 15
#
# Unité d'analyse : le segment (avion x avant/après révision), horloge remise à 0.
# Horizon : T = T_n, instant de la dernière panne du segment.
source("src/config.R")
source("src/power_law.R")

# 1. Données : instants de pannes de chaque segment ("7908", "7908 MO" = après révision).
#    On recumule les intervalles : arrival_time est faux après une révision, car Proschan
#    omet l'intervalle qui la contient. --------------------------------------------
df <- read.csv("data/proschan1963.csv")
df$segment <- paste0(df$plane, ifelse(df$after_overhaul == "True", " MO", ""))
segments <- lapply(split(df$interval, factor(df$segment, unique(df$segment))), cumsum)

# 2. Test d'adéquation, puis estimation et IC si le modèle est retenu -------------
analyze_segment <- function(name) {
  times <- segments[[name]]
  T_n <- max(times)
  gof <- gof_power_law(times)
  row <- data.frame(segment = name, n = length(times), T_n, D = gof$D, p_value = gof$p_value,
                    status = "untestable", beta_hat = NA, beta_low = NA, beta_up = NA,
                    alpha_hat = NA, alpha_low = NA, alpha_up = NA)
  if (is.na(gof$p_value)) return(row)
  row$status <- if (gof$p_value <= RISK) "rejected" else "retained"
  if (row$status == "retained") {
    est <- mle_power_law(times, T_n)
    row[c("beta_hat", "beta_low", "beta_up")] <-
      as.list(c(est$beta_hat, confint_power_law(est, T_n)["beta_exact", ]))
    row[c("alpha_hat", "alpha_low", "alpha_up")] <- as.list(c(est$alpha_hat, confint_alpha_exact(est)))
  }
  row
}
res <- do.call(rbind, lapply(names(segments), analyze_segment))
kept <- res[res$status == "retained", ]

# 3. Figures ----------------------------------------------------------------------

# Applique f à chaque segment retenu (ligne de kept + instants times) et empile les data.frames
for_each_kept <- function(f) {
  out <- do.call(rbind, lapply(seq_len(nrow(kept)), function(i) {
    s <- kept[i, ]
    cbind(segment = s$segment, label = sprintf("%s (n = %d)", s$segment, s$n),
          f(s, segments[[s$segment]]))
  }))
  out$label <- factor(out$label, unique(out$label))
  out
}

# Fig. 13 : N(t) observé, Lambda_hat(t) et enveloppe ponctuelle à 95 % de trajectoires simulées
# sous le modèle ajusté. Contrôle visuel : les paramètres viennent des mêmes données.
set.seed(CONFIG$proschan$seed)
fits <- for_each_kept(function(s, times) {
  t <- seq(0, s$T_n, length.out = 300)
  N <- replicate(CONFIG$proschan$n_paths,
                 findInterval(t, sim_power_law_process(s$alpha_hat, s$beta_hat, s$T_n)))
  data.frame(t, Lambda = (t / s$alpha_hat)^s$beta_hat,
             low = apply(N, 1, quantile, RISK / 2, type = 1),
             up = apply(N, 1, quantile, 1 - RISK / 2, type = 1))
})
observed <- for_each_kept(function(s, times) data.frame(t = c(0, times), N = 0:s$n))

few_breaks <- function(limits) pretty(limits, n = 3)
p_counts <- ggplot(fits, aes(t)) +
  geom_ribbon(aes(ymin = low, ymax = up, fill = "Envelope"), alpha = 0.6) +
  geom_line(aes(y = Lambda, color = "Fitted"), linewidth = 0.8) +
  geom_step(data = observed, aes(y = N, color = "Observed"), linewidth = 0.7) +
  facet_wrap(~ label, scales = "free", ncol = 5) +
  scale_x_continuous(breaks = few_breaks) +
  scale_y_continuous(breaks = few_breaks) +
  scale_fill_manual(values = "grey80", labels = sprintf(
    "Pointwise %g%% envelope (%d simulated paths)", 100 * (1 - RISK), CONFIG$proschan$n_paths)) +
  scale_color_manual(
    values = c(Fitted = PAL[["bad"]], Observed = "grey15"),
    labels = c(Fitted = expression(hat(Lambda)(t) ~ " fitted"),
               Observed = expression(N(t) ~ " observed"))) +
  labs(x = "Time since the start of the segment (h)", y = "Cumulative failures",
       color = NULL, fill = NULL) +
  theme_report(12) +
  theme(strip.text = element_text(size = rel(0.8), margin = margin(2, 0, 2, 0)))
save_fig("fig13_proschan_ajustement.png", p_counts, 1.00, 3.3)

# Fig. 14 : diagrammes des fractiles (Møller, 1976). Sous H0, les beta_hat Y_(i) suivent la
# bissectrice ; la bande est celle du test : |H - F| <= d  <=>  F^{-1}(H - d) <= x <= F^{-1}(H + d).
plot_fractile <- function(name) {
  gof <- gof_power_law(segments[[name]])
  s <- res[res$segment == name, ]
  m <- length(gof$y)
  i <- seq_len(m)
  q_exp <- function(p) qexp(pmin(pmax(p, 0), 1 - 1e-6))
  pts <- data.frame(theo = q_exp((i - 0.5) / m), obs = gof$y / mean(gof$y),
                    low = q_exp(i / m - gof$crit_value), up = q_exp((i - 1) / m + gof$crit_value))
  ggplot(pts, aes(theo)) +
    geom_ribbon(aes(ymin = low, ymax = up), fill = "#9ecae1", alpha = 0.5) +
    geom_abline(linetype = "dashed") +
    geom_point(aes(y = obs), size = 1.8) +
    coord_cartesian(ylim = c(0, 1.15 * max(pts$obs, pts$theo))) +
    labs(title = sprintf("Segment %s (%s)", name, s$status),
         subtitle = sprintf("n = %d; D = %.3f; p-value = %.3f", s$n, s$D, s$p_value),
         x = "Theoretical quantile Exp(1)", y = expression(hat(beta) %*% Y[(i)]))
}
save_fig("fig14_proschan_fractiles.png",
         wrap_plots(lapply(CONFIG$proschan$examples, plot_fractile), nrow = 1), 0.90, 2.1)

# Fig. 15 : intensités estimées, tracées sur [T_1, T_n] (pas d'extrapolation avant T_1)
curves <- for_each_kept(function(s, times) {
  t <- seq(min(times), s$T_n, length.out = 300)
  data.frame(t, lambda = s$beta_hat / s$alpha_hat * (t / s$alpha_hat)^(s$beta_hat - 1),
             trend = if (s$beta_low > 1) "wear-out" else "hPP plausible")
})
p_intensities <- ggplot(curves, aes(t, lambda, group = segment, color = trend)) +
  geom_line(linewidth = 0.8) +
  geom_label(data = curves[!duplicated(curves$segment, fromLast = TRUE), ], aes(label = segment),
             hjust = -0.08, size = 2.9, linewidth = 0, label.padding = unit(0.1, "lines"),
             fill = "white", show.legend = FALSE) +
  scale_y_log10() +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.13))) +
  scale_color_manual(
    values = c("hPP plausible" = PAL[["data"]], "wear-out" = PAL[["alt"]]),
    labels = c("hPP plausible" = expression(1 %in% "95% CI of" ~ beta),
               "wear-out" = expression("95% CI of" ~ beta ~ "above 1"))) +
  labs(x = "Time since the start of the segment (h)",
       y = expression(hat(lambda)(t) ~ " (failures per hour, log scale)"), color = NULL)
save_fig("fig15_proschan_intensites.png", p_intensities, 0.66, 2.8)
