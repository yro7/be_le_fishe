# Modèle du processus de Weibull : simulation, MLE, IC, test d'adéquation.

# 1. Simulation et MLE ----------------------------------------------------------

# Instants de défaillance sur [0, T_end], avec Lambda(t) = (t / alpha)^beta.
# Changement de temps (poly, prop. 4.8) : si les S_k sont les arrivées d'un hPP d'intensité 1,
# les Lambda^{-1}(S_k) = alpha * S_k^(1 / beta) sont celles du processus de Weibull.
sim_power_law_process <- function(alpha, beta, T_end) {
  Lambda_T <- (T_end / alpha)^beta
  # On tire les Exp(1) par blocs jusqu'à dépasser Lambda(T), puis on tronque
  block <- ceiling(Lambda_T + 4 * sqrt(Lambda_T)) + 10
  s <- cumsum(rexp(block))
  while (max(s) <= Lambda_T) s <- c(s, max(s) + cumsum(rexp(block)))
  alpha * s[s <= Lambda_T]^(1 / beta)
}

# Relance le simulateur jusqu'à obtenir au moins n_min défaillances
sim_at_least <- function(n_min, simulate) {
  repeat {
    times <- simulate()
    if (length(times) >= n_min) return(times)
  }
}

# MLE à l'horizon T_end (CT97, section 3.2.3). beta_tilde : estimateur sans biais.
mle_power_law <- function(times, T_end) {
  n <- length(times)
  beta_hat <- n / sum(log(T_end / times))
  list(n = n, beta_hat = beta_hat, beta_tilde = (n - 1) / n * beta_hat,
       alpha_hat = T_end / n^(1 / beta_hat))
}

# 2. Intervalles de confiance ---------------------------------------------------

# IC à horizon fixe, à partir de la sortie de mle_power_law. Une ligne par méthode.
confint_power_law <- function(est, T_end) {
  n <- est$n
  q <- qchisq(c(RISK / 2, 1 - RISK / 2), df = 2 * n)
  u <- c(-1, 1) * qnorm(1 - RISK / 2) / sqrt(n)
  rbind(
    # Exact : sachant N(T) = n, 2 n beta / beta_hat ~ chi2(2n) (CT97, cor. 3.6)
    beta_exact = est$beta_hat / (2 * n) * q,
    # Asymptotique : sqrt(n) (beta_hat / beta - 1) -> N(0, 1)
    beta_asymp = pmax(0, est$beta_hat * (1 + u)),
    # Asymptotique : sqrt(n) / log(T) * log(alpha_hat / alpha) -> N(0, 1)
    alpha_log = est$alpha_hat * exp(u * log(T_end)),
    # Forme linéaire (Wald). CT97 oublie le facteur alpha_hat, exact seulement si alpha = 1.
    alpha_lin = est$alpha_hat * (1 + u * log(T_end))
  )
}

# Loi exacte du pivot beta_hat * log(alpha_hat / alpha) quand T = T_n (CT97, prop. 3.21) :
#   P(pivot <= x) = E[F(2 exp(R (x + log n)))],  F = f.d.r. du chi2(2n),  R ~ Gamma(n - 1, n)
p_alpha_pivot <- function(x, n) {
  integrand <- function(p) {
    r <- qgamma(p, shape = n - 1, rate = n)
    pchisq(2 * exp(r * (x + log(n))), df = 2 * n)
  }
  integrate(integrand, 0, 1, rel.tol = 1e-8, subdivisions = 1000L)$value
}

# IC exact de alpha quand T = T_n : on inverse numériquement la loi du pivot
confint_alpha_exact <- function(est) {
  q <- sapply(c(1 - RISK / 2, RISK / 2), function(p) {
    uniroot(function(x) p_alpha_pivot(x, est$n) - p, c(-5, 5), extendInt = "upX", tol = 1e-8)$root
  })
  est$alpha_hat * exp(-q / est$beta_hat)
}

# 3. Test d'adéquation (Møller, 1976) -------------------------------------------

# Sous H0, les Y_i = log(T / T_i) sont i.i.d. Exp(beta), beta inconnu : test KS avec
# calibration de Lilliefors. Sans T_end, on prend T = T_n et on retire le dernier point.
gof_power_law <- function(times, T_end = NULL) {
  y <- sort(if (is.null(T_end)) log(max(times) / times[-length(times)]) else log(T_end / times))
  if (length(y) < 3) return(list(D = NA, p_value = NA))  # trop peu de points
  # cache = TRUE : la loi de D sous H0 ne dépend que de length(y), on la simule une seule fois
  lc <- KScorrect::LcKS(y, cdf = "pexp", nreps = CONFIG$gof$B, cache = TRUE)
  list(
    y = y, D = lc$D.obs, p_value = lc$p.value,
    p_value_naive = ks.test(y, "pexp", rate = 1 / mean(y))$p.value,  # comme si beta était connu
    crit_value = quantile(lc$D.sim, 1 - RISK, type = 1)
  )
}
