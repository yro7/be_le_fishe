# Paramètres du projet et style des figures. Le modèle (MLE, IC, test) est dans power_law.R.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

ALPHA <- 1.0   # échelle du processus de Weibull simulé
BETA  <- 1.5   # forme
RISK  <- 0.05  # risque : IC à 95 % et test à 5 %

CONFIG <- list(
  # 01 : convergence du MLE
  mle = list(
    path_T = 200, path_n = 3, path_seed = 100,  # trajectoires (convergence p.s.)
    T_values = c(10, 25, 60, 150), M = 2000, seed = 2026
  ),
  # 02 : couverture des IC
  ci = list(T_values = c(3, 5, 10, 20, 40, 80, 150), M = 2000, seed = 2026),
  # 03 : niveau et puissance du test d'adéquation
  gof = list(
    B = 4000,  # tirages Monte-Carlo de LcKS par taille d'échantillon
    mean_N_values = c(5, 10, 20, 40, 80, 150),
    level_betas = c(0.5, 1, 2), M_level = 2000, seed_level = 2026,
    mean_N_hist = 20,        # E[N(T)] de l'histogramme des p-valeurs
    M_power = 1000, seed_power = 2027,
    deltas = c(-3, 2, 4),    # intensité log-linéaire
    rhos   = c(0.25, 4),     # rupture d'intensité en T/2
    shapes = c(0.5, 2, 3)    # renouvellement de Weibull
  ),
  # 04 : données de Proschan
  proschan = list(
    examples = c("7907", "7912", "7913"),  # segments des diagrammes des fractiles
    n_paths = 2000, seed = 2028            # enveloppe simulée de la figure 13
  )
)

# Vert = méthode retenue, rouge = méthode naïve ou asymptotique, noir = référence théorique
PAL <- c(good = "#31a354", bad = "firebrick", ref = "black",
         data = "#3182bd", alt = "#e6550d", other = "#756bb1")

theme_report <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(size = rel(1), face = "plain"),
      plot.subtitle = element_text(size = rel(0.85), colour = "grey30"),
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text = element_text(size = rel(0.85), face = "plain"),
      legend.position = "bottom",
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(4, "pt"),
      plot.margin = margin(4, 6, 4, 4)
    )
}
theme_set(theme_report())

# Enregistre une figure. width_frac = largeur du \includegraphics (fraction de \textwidth, 6,38 po),
# height_in = hauteur dans le PDF. L'échelle 0,75 garde la même taille de police partout.
save_fig <- function(name, plot, width_frac, height_in) {
  ggsave(file.path("report/figures", name), plot,
         width = width_frac * 6.38 / 0.75, height = height_in / 0.75, dpi = 300)
}
