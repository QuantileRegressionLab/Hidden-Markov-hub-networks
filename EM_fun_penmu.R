# ==============================================================================
# EM_fun_penmu.R
# ==============================================================================
# PURPOSE    : PEM algorithm with penalization on the mean vector µ in the M-step.
# DEPENDS ON : sumdiffabs(), l.forward(), l.backward() defined in EM_fun.R
#              (this file must be loaded AFTER EM_fun.R using source())
#
# PENALTY ON µ
#   - Ridge (L2) : for mu_type %in% c("constant", "variable", "sparse&var")
#       closed-form solution: µ_k = (ν_k Θ_k + 2λ_µ I)^{-1} ν_k Θ_k ȳ_k
#       where ν_k = Σ_t γ̂_t(k), ȳ_k = weighted mean of the observations.
#       When λ_µ = 0  →  matches the unpenalized update exactly.
#
#   - Lasso (L1) : for mu_type == "sparse"
#       coordinate descent on µ_kj:
#         µ_kj = S( ȳ_kj - Σ_{ℓ≠j} [Θ_k]_{jℓ}/[Θ_k]_{jj} (µ_kℓ - ȳ_kℓ),
#                   λ_µ / (ν_k [Θ_k]_{jj}) )
#       where S(z,τ) = sign(z) max(|z|−τ, 0) is the soft-thresholding operator.
#
# NEW PARAMETERS compared to em.glasso():
#   lambda_mu  : scalar >= 0    (penalty on µ; 0 = no penalty)
#   mu_type    : string         ("constant","variable","sparse","sparse&var")
#   cd_tol     : tolerance for Lasso coordinate descent (default 1e-6)
#   cd_maxit   : max iterations for coordinate descent (default 200)
# ==============================================================================


# ------------------------------------------------------------------------------
# Soft-threshold (usato dal Lasso CD)
# ------------------------------------------------------------------------------
soft_thresh <- function(z, tau) sign(z) * pmax(abs(z) - tau, 0)


# ------------------------------------------------------------------------------
# Ridge M-step for µ_k  (closed-form solution)
#   mu_wls : weighted mean (vector p)  — warm start and target without penalty
#   Theta_k: current estimate of Θ_k (p x p)
#   nu_k   : effective weight = sum(gamma_hat[k, ])
#   lam    : lambda_mu
# ------------------------------------------------------------------------------
mstep_mu_ridge <- function(mu_wls, Theta_k, nu_k, lam) {
  if (lam == 0) return(mu_wls)
  p   <- length(mu_wls)
  A   <- nu_k * Theta_k + 2 * lam * diag(p)  # def. positiva
  rhs <- nu_k * (Theta_k %*% mu_wls)
  as.vector(solve(A, rhs))
}


# ------------------------------------------------------------------------------
# M-step Lasso for µ_k  (coordinate descent)
#   mu_wls : weighted mean (warm start)
#   Theta_k: current estimate of Θ_k (p x p)
#   nu_k   : effective weight
#   lam    : lambda_mu
#   tol, maxit : CD stopping criteria
# ------------------------------------------------------------------------------
mstep_mu_lasso <- function(N, mu_wls, Theta_k, nu_k, w_mu_k, lam, tol = 1e-6, maxit = 200) {
  if (lam == 0) return(mu_wls)
  p      <- length(mu_wls)
  mu_cur <- mu_wls           # warm start
  diag_T <- diag(Theta_k)   # diagonal vector

  for (iter in seq_len(maxit)) {
    mu_old <- mu_cur
    for (j in seq_len(p)) {
      off_j      <- Theta_k[j, -j]
      partial_res <- mu_wls[j] -
        sum(off_j * (mu_cur[-j] - mu_wls[-j])) / diag_T[j]
      tau        <- (lam * sqrt(nu_k / N) * w_mu_k[j]) / (nu_k * diag_T[j])
      mu_cur[j]  <- soft_thresh(partial_res, tau)
    }
    if (max(abs(mu_cur - mu_old)) < tol) break
  }
  mu_cur
}


# ==============================================================================
# em.glasso.penmu()
# Drop-in replacement di em.glasso() con penalità su µ.
# Tutti gli argomenti originali sono mantenuti identici; i nuovi sono
# lambda_mu, mu_type, cd_tol, cd_maxit.
# ==============================================================================
em.glasso.penmu <- function(
    Y,
    K,
    delta,
    gamma,
    method,
    mu,
    Sigma,
    Theta,
    rho,
    lambda_mu   = 0,
    mu_type     = "constant",
    cd_tol      = 1e-6,
    cd_maxit    = 200,
    iterMax     = 3e2,
    err         = 1e-04,
    m.err       = 0,
    traceEM     = FALSE
) {

  use_lasso  <- mu_type %in% c("sparse", "sparse&var")

  start_time <- Sys.time()
  N          <- nrow(Y)
  d          <- ncol(Y)

  dif        <- Inf
  t.iter     <- 0
  llkold_pen <- -10^250
  rho_Matrix <- replicate(K, matrix(0, nrow = d, ncol = d), simplify = FALSE)

  while (dif > err & t.iter < iterMax) {
    t.iter <- t.iter + 1

    # ----------------------------------------------------------------
    # Stabilizing Sigma (mimimum eigenvalues at 1e-4)
    # ----------------------------------------------------------------
    for (j in seq_len(K)) {
      eigs       <- eigen(Sigma[[j]], symmetric = TRUE)
      vals       <- pmax(eigs$values, 1e-4)
      Sigma[[j]] <- eigs$vectors %*% diag(vals) %*% t(eigs$vectors)
    }

    # ----------------------------------------------------------------
    # E-step: emissioni, forward-backward, posterior
    # ----------------------------------------------------------------
    emission_probs <- sapply(seq_len(K), function(j)
      mvtnorm::dmvnorm(x = Y, mean = mu[j, ], sigma = Sigma[[j]]))
    emission_probs[emission_probs == 0] <- 1e-300

    la <- l.forward(delta = delta, gamma = gamma, K = K,
                    emission_probs = emission_probs)
    lb <- l.backward(delta = delta, gamma = gamma, K = K,
                     emission_probs = emission_probs)

    c_val <- max(la[, N])
    llk   <- c_val + log(sum(exp(la[, N] - c_val)))
    if (is.nan(llk)) { t.iter <- iterMax; break }

    post.hmm <- matrix(NA, nrow = K, ncol = N)
    for (j in seq_len(K))
      post.hmm[j, ] <- exp(la[j, ] + lb[j, ] - llk)

    # ----------------------------------------------------------------
    # M-step: delta
    # ----------------------------------------------------------------
    delta.next <- exp(la[, 1] + lb[, 1] - llk)
    delta.next <- delta.next / sum(delta.next)

    # ----------------------------------------------------------------
    # M-step: gamma
    # ----------------------------------------------------------------
    gamma.next <- matrix(NA, nrow = K, ncol = K)
    for (j in seq_len(K)) {
      for (k in seq_len(K)) {
        tmp <- exp(la[j, 1:(N - 1)] +
                     log(emission_probs[2:N, k]) +
                     lb[k, 2:N] - llk)
        tmp[tmp ==  Inf] <- 1
        tmp[tmp == -Inf] <- 0
        gamma.next[j, k] <- gamma[j, k] * sum(tmp)
      }
    }
    gamma.next <- gamma.next / apply(gamma.next, 1, sum)

    # ----------------------------------------------------------------
    # M-step: µ e Sigma/Theta
    # ----------------------------------------------------------------
    mu.next    <- matrix(NA, nrow = K, ncol = d)
    Sigma.next <- Theta.next <- W.ada <- W.hw <-
      replicate(K, matrix(NA, d, d), simplify = FALSE)
    bic_hgl <- c()

    for (j in seq_len(K)) {

      nu_j   <- sum(post.hmm[j, ])                       # peso effettivo
      mu_wls <- colSums(post.hmm[j, ] * Y) / nu_j        # media pesata

      # -- Aggiornamento µ penalizzato ----------------------------------
      if (lambda_mu > 0) {
        # Usa Theta[[j]] dell'iterazione corrente come stima di Θ_k.
        # Al primo passo usa l'inizializzazione da glassoK_penmu().
        Theta_cur <- Theta[[j]]
        if (use_lasso) {
          mu.next[j, ] <- mstep_mu_lasso(
            N = N,
            mu_wls  = mu_wls,
            Theta_k = Theta_cur,
            nu_k    = nu_j,
            w_mu_k = 1/(abs(mu_wls) + 1e-4),
            lam     = lambda_mu,
            tol     = cd_tol,
            maxit   = cd_maxit
          )
        } else {
          mu.next[j, ] <- mstep_mu_ridge(
            mu_wls  = mu_wls,
            Theta_k = Theta_cur,
            nu_k    = nu_j,
            lam     = lambda_mu
          )
        }
      } else {
        # lambda_mu == 0: comportamento identico a em.glasso()
        mu.next[j, ] <- mu_wls
      }

      # -- Sigma pesata (centrata su µ penalizzato) ----------------------
      mu_mat         <- matrix(mu.next[j, ], nrow = N, ncol = d, byrow = TRUE)
      Sigma.next[[j]] <- wcrossprod(
        x = Y - mu_mat,
        y = Y - mu_mat,
        w = post.hmm[j, ]
      ) / nu_j

      # -- Controllo overfitting ----------------------------------------
      if (nu_j < d + floor(0.05 * d)) {
        Theta.next[[j]] <- diag(1, d)
        Sigma.next[[j]] <- diag(1, d)
        next
      }

      # -- M-step Theta (identico a em.glasso) --------------------------
      if (method == "glasso") {

        foo <- glasso(
          s                = Sigma.next[[j]],
          rho              = 2 * rho * sqrt(nu_j / N) / nu_j,
          penalize.diagonal = FALSE
        )
        Sigma.next[[j]] <- foo$w
        Theta.next[[j]] <- foo$wi

      } else if (method == "adaptive") {

        W.ada[[j]] <- abs(1 / solve(Sigma.next[[j]] + diag(1e-3, d)))
        W.ada[[j]][W.ada[[j]] > quantile(W.ada[[j]], 0.99)] <-
          quantile(W.ada[[j]], 0.99)
        rho_Matrix[[j]] <- rho * W.ada[[j]]
        foo <- glasso(
          s                = Sigma.next[[j]],
          rho              = rho_Matrix[[j]] * 2 * sqrt(nu_j / N) / nu_j,
          penalize.diagonal = FALSE,
          zero             = NULL
        )
        Sigma.next[[j]] <- foo$w
        Theta.next[[j]] <- foo$wi

      } else if (method == "hgl") {

        foo <- hglasso(
          S       = Sigma.next[[j]],
          lambda1 = 0.4,
          lambda2 = 2 * rho * sqrt(nu_j / N) / nu_j,
          lambda3 = 2
        )
        Theta.next[[j]] <- foo$Theta
        Sigma.next[[j]] <- solve(Theta.next[[j]])
        bic_hgl[j]      <- hglassoBIC(x = foo, S = Sigma.next[[j]], c = 0.5)

      } else if (method == "hubs.w") {

        W.hw[[j]] <- weightMat(
          Theta_est = solve(Sigma.next[[j]] + diag(1e-3, d))
        )
        if (sum(is.infinite(W.hw[[j]])) >= 1) {
          zero.hw <- which(W.hw[[j]] == Inf, arr.ind = TRUE)
        } else {
          zero.hw <- NULL
          W.hw[[j]][W.hw[[j]] > quantile(W.hw[[j]], 0.99)] <-
            quantile(W.hw[[j]], 0.99)
        }
        rho_Matrix[[j]] <- rho * W.hw[[j]]
        foo <- glasso(
          s                = Sigma.next[[j]],
          rho              = rho_Matrix[[j]] * 2 * sqrt(nu_j / N) / nu_j,
          penalize.diagonal = FALSE,
          zero             = zero.hw
        )
        Sigma.next[[j]] <- foo$w
        Theta.next[[j]] <- foo$wi

      }
    } # fine loop su j

    # ----------------------------------------------------------------
    # Log-likelihood penalizzata su Theta (come in em.glasso)
    # ----------------------------------------------------------------
    llk_pen <- llk - rho * sum(abs(unlist(Theta.next))) - lambda_mu * sum(abs(mu.next))

    # ----------------------------------------------------------------
    # Criterio di convergenza (identico a em.glasso)
    # ----------------------------------------------------------------
    crit_mu <- 0
    crit_Sigma <- 0
    for (j in seq_len(K)) {
      crit_mu <- crit_mu + sumdiffabs(mu[j, ], mu.next[j, ])
      crit_Sigma <- crit_Sigma + sumdiffabs(Sigma[[j]], Sigma.next[[j]])
    }
    dif <- sum(abs(delta - delta.next)) +
      sum(abs(gamma - gamma.next)) +
      crit_Sigma +
      crit_mu

    if (traceEM)
      print(round(c(t.iter, dif, llk_pen), 10))

    delta      <- delta.next
    gamma      <- gamma.next
    Sigma      <- Sigma.next
    Theta      <- Theta.next
    mu         <- mu.next
    llkold_pen <- llk_pen

  } # fine while

  end_time <- Sys.time()
  timetot  <- end_time - start_time

  if (t.iter == iterMax)
    cat(paste("\nNo convergence after", iterMax, "iterations\n\n"))

  # ----------------------------------------------------------------
  # Criteri informativi (identici a em.glasso)
  # ----------------------------------------------------------------
  Df <- sapply(seq_len(K), function(j)
    sum(abs(mu[j, ]) > 0) + sum(Theta[[j]][lower.tri(Theta[[j]], diag = TRUE)] != 0))
  pi_k      <- rowSums(post.hmm) / N
  n.par     <- K * (K - 1) + sum(Df)
  aic.crit  <- -2 * llk + 2 * n.par
  bic.crit  <- -2 * llk + log(N) * n.par
  icl.crit  <- bic.crit -
    2 * sum(post.hmm * ifelse(post.hmm > 0, log(post.hmm), 0))
  mmdl.crit <- -2 * llk + log(N) * K * (K - 1) + sum(log(N * pi_k) * Df)
  crit <- list(
    AIC     = aic.crit,
    BIC     = bic.crit,
    ICL     = icl.crit,
    MMDL    = mmdl.crit,
    BIC_hgl = c(unlist(bic_hgl))
  )

  list(
    iterations     = t.iter,
    K              = K,
    dif            = dif,
    loglik         = llk,
    mu             = mu,
    Sigma          = Sigma,
    delta          = delta,
    gamma          = gamma,
    post           = post.hmm,
    emission_probs = emission_probs,
    crit           = crit,
    Theta          = Theta,
    timetot        = timetot,
    n.par_BIC      = n.par,
    nonzero_edges  = Df,
    lambda_mu_used = lambda_mu,
    mu_type_used   = mu_type
  )
}
