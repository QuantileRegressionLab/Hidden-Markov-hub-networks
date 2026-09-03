sumdiffabs <- function(x, y) {
  out <- sum(abs(x - y)^2)
  return(out)
}

# log-forward
l.forward = function(delta, gamma, K, emission_probs) {
  ns = nrow(emission_probs)
  l.alpha = matrix(NA, ns, K)
  foo = delta * emission_probs[1, ]
  sumfoo = sum(foo)
  lscale = log(sumfoo)
  foo = foo / sumfoo
  l.alpha[1, ] = log(foo) + lscale
  for (t in 2:ns) {
    foo = foo %*% gamma * emission_probs[t, ]
    sumfoo = sum(foo)
    lscale = lscale + log(sumfoo)
    foo = foo / sumfoo
    l.alpha[t, ] = log(foo) + lscale
  }
  l.alpha = t(l.alpha)
  return(l.alpha)
}
#############
# log-backward
l.backward = function(delta, gamma, K, emission_probs) {
  ns = nrow(emission_probs)
  l.beta = matrix(NA, ns, K)
  l.beta[ns, ] = rep(0, K)
  foo = rep(1 / K, K)
  lscale = log(K)
  for (t in (ns - 1):1) {
    foo = gamma %*% (emission_probs[t + 1, ] * foo)
    l.beta[t, ] = log(foo) + lscale
    sumfoo = sum(foo)
    foo = foo / sumfoo
    lscale = lscale + log(sumfoo)
  }
  l.beta = t(l.beta)
  return(l.beta)
}



em.glasso <- function(
  Y,
  K,
  delta,
  gamma,
  method,
  mu,
  Sigma,
  Theta,
  rho,
  iterMax = 3e2,
  err = 1e-04,
  m.err = 0,
  traceEM
) {
  start_time = Sys.time()
  N <- nrow(Y)
  d <- ncol(Y)

  dif <- Inf
  t.iter <- 0
  llkold_pen <- -10^250
  rho_Matrix <- replicate(K, matrix(0, nrow = d, ncol = d), simplify = F)

  while (dif > err & t.iter < iterMax) {
    t.iter <- t.iter + 1
    # avoid small eigenvalues
    for (j in 1:K) {
      eigs <- eigen(Sigma[[j]], symmetric = TRUE)
      vals <- pmax(eigs$values, 1e-4) # mimimum threshold
      Sigma[[j]] <- eigs$vectors %*% diag(vals) %*% t(eigs$vectors)
    }
    emission_probs = sapply(1:K, function(j) {
      mvtnorm::dmvnorm(x = Y, mean = mu[j, ], sigma = Sigma[[j]])
    })
    emission_probs[emission_probs == 0] = 10^-300

    #forward probs
    la = l.forward(
      delta = delta,
      gamma = gamma,
      K = K,
      emission_probs = emission_probs
    )
    #backward probs
    lb = l.backward(
      delta = delta,
      gamma = gamma,
      K = K,
      emission_probs = emission_probs
    )

    c = max(la[, N])
    llk = c + log(sum(exp(la[, N] - c)))
    if (is.nan(llk)) {
      t.iter = iterMax
      break
    }
    #print(paste("llk=",llk,";c=",c))
    post.hmm = matrix(NA, nrow = K, ncol = N)
    for (j in 1:K) {
      post.hmm[j, ] = exp(la[j, ] + lb[j, ] - llk)
    }

    #Delta estimate
    delta.next = exp(la[, 1] + lb[, 1] - llk)
    delta.next = delta.next / sum(delta.next)

    #Gamma estimate
    gamma.next = matrix(NA, nrow = K, ncol = K)
    for (j in 1:K) {
      for (k in 1:K) {
        tmp = exp(
          la[j, 1:(N - 1)] +
            log(emission_probs[2:N, k]) +
            lb[k, 2:N] -
            llk
        )
        tmp[tmp == Inf] <- 1
        tmp[tmp == -Inf] <- 0
        gamma.next[j, k] = gamma[j, k] * sum(tmp)
      }
    }
    gamma.next = gamma.next / apply(gamma.next, 1, sum)

    # Mu, Sigma estimates
    mu.next = matrix(NA, nrow = K, ncol = d)
    Sigma.next = Theta.next <- V_diag <- W.ada <- W.hw <- replicate(
      K,
      matrix(NA, d, d),
      simplify = F
    )
    bic_hgl <- c()
    for (j in 1:K) {
      mu.next[j, ] = colSums(post.hmm[j, ] * Y) / sum(post.hmm[j, ])
      Sigma.next[[j]] = wcrossprod(
        x = Y - matrix(mu.next[j, ], nrow = N, ncol = d, byrow = TRUE),
        y = Y - matrix(mu.next[j, ], nrow = N, ncol = d, byrow = TRUE),
        w = post.hmm[j, ]
      ) /
        sum(post.hmm[j, ])
      # Sigma.next[[j]] <- make.positive.definite(m = Sigma.next[[j]])
      
      # Control on the overfitting and minimum number of obs per state
      if (sum(post.hmm[j, ]) < d + floor(0.05 * d)) {
        Theta.next[[j]] <- diag(1, d)
        Sigma.next[[j]] <- diag(1, d)
        next
      }

      if (method == "glasso") {
        foo <- glasso(
          s = Sigma.next[[j]],
          rho = 2 * rho * sqrt(sum(post.hmm[j, ]) / N) / sum(post.hmm[j, ]),
          penalize.diagonal = F
        )
        Sigma.next[[j]] <- foo$w
        Theta.next[[j]] <- foo$wi # inverse of var-cov matrix
      } else if (method == "adaptive") {
        W.ada[[j]] = abs(1 / solve(Sigma.next[[j]] + diag(10e-04, d)))
        W.ada[[j]][W.ada[[j]] > quantile(W.ada[[j]], probs = 0.99)] <- quantile(
          W.ada[[j]],
          probs = 0.99
        )
        rho_Matrix[[j]] <- rho * W.ada[[j]]
        zero.ada = NULL # which(W.ada == "Inf", arr.ind = T)
        foo <- glasso(
          s = Sigma.next[[j]],
          rho = rho_Matrix[[j]] *
            2 *
            sqrt(sum(post.hmm[j, ]) / N) /
            sum(post.hmm[j, ]),
          penalize.diagonal = F,
          zero = zero.ada
        )
        Sigma.next[[j]] <- foo$w
        Theta.next[[j]] <- foo$wi # inverse of var-cov matrix
      } else if (method == "hgl") {
        foo <- hglasso(
          S = Sigma.next[[j]],
          lambda1 = 0.4,
          lambda2 = 2 * rho * sqrt(sum(post.hmm[j, ]) / N) / sum(post.hmm[j, ]),
          lambda3 = 2
        )
        Theta.next[[j]] <- foo$Theta # inverse of var-cov matrix
        Sigma.next[[j]] <- solve(Theta.next[[j]])
        bic_hgl[j] <- hglassoBIC(x = foo, S = Sigma.next[[j]], c = 0.5)
      } else if (method == "hubs.w") {
        W.hw[[j]] = weightMat(
          Theta_est = solve(Sigma.next[[j]] + diag(10e-04, d))
        )
        #### Caso classico
        if (sum(is.infinite(W.hw[[j]])) > 1) {
          zero.hw = which(W.hw[[j]] == "Inf", arr.ind = T)
        } else {
          zero.hw = NULL
          W.hw[[j]][W.hw[[j]] > quantile(W.hw[[j]], probs = 0.99)] <- quantile(
            W.hw[[j]],
            probs = 0.99
          )
        }        
        ###
        rho_Matrix[[j]] <- rho * W.hw[[j]]
        foo <- glasso(
          s = Sigma.next[[j]],
          rho = rho_Matrix[[j]] *
            2 *
            sqrt(sum(post.hmm[j, ]) / N) /
            sum(post.hmm[j, ]),
          penalize.diagonal = F,
          zero = zero.hw
        )
        Sigma.next[[j]] <- foo$w
        Theta.next[[j]] <- foo$wi # inverse of var-cov matrix
      }
    } #loop on j

    Theta.next_nodiag = lapply(1:K, function(j) {
      (Theta.next[[j]])[lower.tri(Theta.next[[j]])]
    })
    llk_pen = llk - rho * sum(abs(unlist(Theta.next)))

    # Set Convergence Criterion
    for (j in 1:K) {
      crit_mu <- sumdiffabs(mu[j, ], mu.next[j, ])
      crit_Sigma <- sumdiffabs(Sigma[[j]], Sigma.next[[j]])
    }

    dif <- sum(
      sum(abs(delta - delta.next)) +
        sum(abs(gamma - gamma.next)) +
        sum(abs(crit_Sigma)) +
        sum(abs(crit_mu))
    )
    #
    
    if (traceEM) {
      print(round(c(t.iter, dif, llk_pen), digits = 10))
    }

    delta = delta.next
    gamma = gamma.next
    Sigma = Sigma.next
    Theta = Theta.next
    mu = mu.next

    llkold_pen = llk_pen
  } #while loop

  end_time = Sys.time()
  timetot = end_time - start_time

  #info.criteria
  Df <- sapply(1:K, function(j) {
    d + sum(Theta[[j]][lower.tri(Theta[[j]], diag = T)] != 0)
  })
  pi_k <- rowSums(post.hmm) / N
  n.par = K * (K - 1) + sum(Df)
  aic.crit = -2 * llk + 2 * n.par
  bic.crit = -2 * llk + log(N) * n.par
  icl.crit = bic.crit -
    2 * sum(post.hmm * ifelse(post.hmm > 0, log(post.hmm), 0))
  mmdl.crit = -2 * llk + log(N) * K * (K - 1) + sum(log(N * pi_k) * Df)
  crit = list(
    AIC = aic.crit,
    BIC = bic.crit,
    ICL = icl.crit,
    MMDL = mmdl.crit,
    BIC_hgl = c(unlist(bic_hgl))
  )

  if (t.iter == iterMax) {
    cat(paste("\nNo convergence after", iterMax, "iterations\n\n"))
  }

  outlist <- list(
    iterations = t.iter,
    K = K,
    dif = dif,
    loglik = llk,
    mu = mu,
    Sigma = Sigma,
    delta = delta,
    gamma = gamma,
    post = post.hmm,
    emission_probs = emission_probs,
    crit = crit,
    Theta = Theta,
    timetot = timetot,
    n.par_BIC = n.par,
    nonzero_edges = Df
  )

  #Output
  return(outlist)
}
