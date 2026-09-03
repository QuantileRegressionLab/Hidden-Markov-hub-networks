# ==============================================================================
# Workhorse_penmu.R
# ==============================================================================
# SCOPO  : Aggiunge glassoK_penmu(), wrapper di glassoK() che passa lambda_mu
#          e mu_type a em.glasso.penmu().
#          Tutte le altre funzioni (simulate_scenario_i, weightMat, ecc.)
#          restano in Workhorse_3.R e vanno caricate insieme a questo file.
# DIPENDE: Workhorse_3.R  (per glassoK, weightMat, ecc.)
#          EM_fun.R        (per sumdiffabs, l.forward, l.backward)
#          EM_fun_penmu.R  (per em.glasso.penmu)
# ==============================================================================

glassoK_penmu <- function(
    K,
    n,
    p,
    X,
    lambda,
    method,
    lambda_mu  = 0,
    mu_type    = "constant",
    cd_tol     = 1e-6,
    cd_maxit   = 200,
    iterMax    = 3e2,
    err        = 1e-04,
    m.err      = 0,
    traceEM    = TRUE
) {

  # -- Inizializzazione identica a glassoK() --------------------------------
  delta.s <- runif(K)
  delta.s <- delta.s / sum(delta.s)
  Sigma.s <- Theta.s <- replicate(K, matrix(0, p, p), simplify = FALSE)
  mu.s    <- matrix(0, K, p)

  max_attempts <- 1
  attempts     <- 0
  repeat {
    lk      <- kmeans(X, K, nstart = 50)
    # lk      <- pam(X, K, nstart = 50)
    # lk$cluster <- sample(K, n, replace = T)
    hmm_init <- markovchainFit(lk$cluster)
    delta.s  <- rep(0, K)
    delta.s[lk$cluster[1]] <- 1
    gamma.s  <- hmm_init$estimate@transitionMatrix

    valid_clusters <- all(sapply(seq_len(K),
                                 function(i) sum(lk$cluster == i) >= p / 4))
    if (valid_clusters || attempts >= max_attempts) break
    attempts <- attempts + 1
  }

  for (j in seq_len(K)) {
    mu.s[j, ]   <- colMeans(X[lk$cluster == j, ])
    Sigma.s[[j]] <- var(X[lk$cluster == j, ])
    Theta.s[[j]] <- solve(Sigma.s[[j]] + diag(1e-3, p))
  }

  # -- Chiama em.glasso.penmu() invece di em.glasso() ----------------------
  out <- em.glasso.penmu(
    Y          = X,
    K          = K,
    delta      = delta.s,
    gamma      = gamma.s,
    method     = method,
    mu         = mu.s,
    Sigma      = Sigma.s,
    Theta      = Theta.s,
    rho        = lambda,
    lambda_mu  = lambda_mu,
    mu_type    = mu_type,
    cd_tol     = cd_tol,
    cd_maxit   = cd_maxit,
    iterMax    = iterMax,
    err        = err,
    m.err      = m.err,
    traceEM    = traceEM
  )

  return(out)
}
