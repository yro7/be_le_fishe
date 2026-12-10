# Centralise la config et les constantes du proejt. Le modèle (MLE, etc) sont dans @power_lab.R.

CONFIG <- list(

  # Config processus de Weibull
  model = list(
    alpha_true = 1.0,   # param d'échelle
    beta_true  = 1.5    # param de forme
  ),
  
  # α pour IC
  conf_level = 0.95,
  
  # 01_ : mle
  mle = list(
    # Convergence ps le long de trajectoires
    as_T_max      = 200,   # horizon maximal d'une trajectoire
    as_n_traj     = 3,     # nombre de trajectoires tracées
    as_n_points   = 400,   # points de la grille en t
    as_min_events = 10,    # nombre minimal d'événements sur [0, T_max]
    as_seed_base  = 100,   # graine de la trajectoire i : as_seed_base + i
    # Normalité asymptotique et biais (Monte-Carlo)
    T_values = c(10, 25, 60, 150),
    M        = 2000,       # réplications par horizon
    min_n    = 2,          # trajectoires avec moins d'événements : retirées
    seed     = 2026
  ),

  # 02_ : couverture des IC
  ci = list(
    T_values   = c(3, 5, 10, 20, 40, 80, 150),
    M          = 2000,     # réplications par horizon
    min_n      = 2,
    seed       = 2026,
    n_kept     = 60,       # réplications conservées par horizon pour les segments
    T_segments = 5,        # horizon de la figure des segments
    n_segments = 45        # segments affichés
  ),

  # 03 : niveau et puissance du test d'adéquation
  gof = list(
    B              = 4000, # nreps de LcKS : une simulation par taille m, mise en cache
    min_m          = 3,    # taille minimale de l'échantillon exponentiel testé
    min_n          = 3,    # trajectoires avec moins d'événements : retirées
    mean_N_values  = c(5, 10, 20, 40, 80, 150),
    # Niveau sous H0
    level_beta_values = c(0.5, 1.0, 2.0),
    M_level           = 2000,
    seed_level        = 2026,
    mean_N_hist       = 20,  # E[N(T)] de l'histogramme des p-valeurs
    # Puissance contre les alternatives hors modèle
    M_power      = 1000,
    seed_power   = 2027,
    T_alt        = 100,      # horizon des alternatives normalisées
    delta_values = c(-3, 2, 4),       # intensité log-linéaire
    rho_values   = c(0.25, 4),        # rupture d'intensité en T/2
    shape_values = c(0.5, 2, 3),      # renouvellement de Weibull
    # Diagrammes des fractiles d'exemple
    examples = list(seed = 7, beta = 1.5, mean_N = 30, delta = -3, rho = 0.25)
  ),

  # 04 : données de Proschan
  proschan = list(
    file     = "data/proschan1963.csv",
    seed     = 2028,   # p-valeurs calibrées par Monte-Carlo
    examples = c("7907", "7912", "7913"),  # segments des diagrammes des fractiles
    n_paths  = 2000    # trajectoires simulées pour l'enveloppe de la fig. 13
  )
)

# ------------------------------------------------------------------------------
# Figures : thème, palette et export communs (aspect uniforme dans le rapport)
# ------------------------------------------------------------------------------
# Chaque figure est enregistrée à sa taille finale dans le PDF divisée par FIG_SCALE :
# une police de 11 pt dans R s'affiche donc à la même taille (~8 pt) dans toutes les figures.
# width_frac doit être égal à la largeur de \includegraphics (en fraction de \textwidth).
TEXTWIDTH_IN <- 6.38  # \textwidth du rapport (A4, marges de 2,4 cm)
FIG_SCALE    <- 0.75

# Palette : vert = méthode retenue (exacte, calibrée, sans biais), rouge = méthode naïve
# ou asymptotique, noir = référence théorique, bleu/orange/violet = catégories neutres.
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

#' @param width_frac Largeur finale en fraction de \textwidth (= \includegraphics)
#' @param height_in  Hauteur finale dans le PDF, en pouces
save_report_fig <- function(path, plot, width_frac, height_in) {
  ggsave(path, plot, width = width_frac * TEXTWIDTH_IN / FIG_SCALE,
         height = height_in / FIG_SCALE, dpi = 300)
}
