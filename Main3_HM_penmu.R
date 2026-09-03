# ==============================================================================
# Main3_HM_penmu.R
# ==============================================================================
# SCOPO   : Simulazioni HMM con penalizzazione su µ nell'M-step.
#           Estende Main3_HM_rev.R aggiungendo:
#             - selezione congiunta di (rho, lambda_mu) via BIC su griglia 2D
#             - supporto ai quattro mu_type ("constant","variable","sparse","sparse&var")
#             - tracciatura del lambda_mu selezionato negli output
#
# INPUT   : param_grid.rds / param_grid3K.rds  (identici a without_mu_est)
# OUTPUT  : SimHM_penmu_{K}K{Scenario}_Sim{B}mu{centers}_{mu_type}.xlsx
#           results_penmu_*.RData  (uno per combinazione di parametri)
#
# DIPENDE : Workhorse_3.R, Workhorse_penmu.R, EM_fun.R, EM_fun_penmu.R
# ==============================================================================

rm(list = ls())

Sys.setenv(OPENBLAS_NUM_THREADS = 1)
Sys.setenv(MKL_NUM_THREADS      = 1)
Sys.setenv(OMP_NUM_THREADS      = 1)

lib   <- "/media/luca-merlo/Windows/LUCA/Ricerca R/Abbas khalili/Abbas_BF/Abbas/HMhubs/Scripts/sim/principal/no_high_dim/with_mu_est/"
setwd(lib)
repos <- "http://cran.uk.r-project.org"
.libPaths(c(.libPaths(), lib))

source("Workhorse_3.R")
source("EM_fun.R")
source("EM_fun_penmu.R")    # definisce em.glasso.penmu, mstep_mu_ridge, mstep_mu_lasso
source("Workhorse_penmu.R") # definisce glassoK_penmu

library(Matrix)
library(MASS)
library(mvtnorm)
library(glasso)
library(foreach)
library(igraph)
library(parallel)
library(doParallel)
library(hglasso)
library(markovchain)
library(car)
library(openxlsx)

ncores <- parallel::detectCores()
cl     <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)
invisible(parallel::clusterEvalQ(
  cl = cl,
  c(
    .libPaths(getwd()),
    source("Workhorse_3.R"),
    source("EM_fun.R"),
    source("EM_fun_penmu.R"),
    source("Workhorse_penmu.R"),
    library(markovchain),
    library(glasso),
    library(car),
    library(hglasso),
    library(mvtnorm),
    library(MASS)
  )
))

# ==============================================================================
# SCENARIO SETTINGS  —  modificare qui prima di ogni run
# ==============================================================================

Scenario <- "Scen1"   # "Scen1" o "Scen2"
K       <- 3
mu_type <- "sparse"   # "constant" | "variable" | "sparse" | "sparse&var"
sep <- "high" # "low" | "high"
sep_deg <- ifelse(sep == "low", 0.25, 1)
iterMax = 1e2


if (Scenario == "Scen1") {
  hub_prob     <- 0.8
  non_hub_prob <- 0.01
} else {
  hub_prob     <- 0.3
  non_hub_prob <- 0.01
}

centers <- switch(
  as.character(K),
  "2" = sep_deg * c(-2,  2),
  "3" = sep_deg * c(-3, 0, 3)
)

# ==============================================================================
# PARAMETER GRID
# ==============================================================================

param_grid <- if (K == 2) readRDS("param_grid.rds") else readRDS("param_grid3K.rds")

# ==============================================================================
# LAMBDA GRIDS
# ==============================================================================

B        <- 20 #  50
nlambda  <- 25 #  30   # griglia rho  (ridotta rispetto a Main3_HM_rev per la 2D)
nlambda_mu <- 6 # 10  # griglia lambda_mu

# Griglia rho: stessa logica di Main3_HM_rev
lambda_rho <- exp(seq(log(1), log(200), length.out = nlambda))

# Griglia lambda_mu: range ragionevole da 0 (nessuna penalità) a valori moderati.
# 0 è incluso per permettere al BIC di scegliere "nessuna penalità" se opportuno.
lambda_mu_grid <- exp(seq(log(0.5), log(10), length.out = nlambda_mu))
# lambda_mu_grid <- c(0, exp(seq(log(0.01), log(10), length.out = nlambda_mu - 1)))

# ==============================================================================
# HELPER FUNCTIONS  (identiche a Main3_HM_rev.R)
# ==============================================================================

rmse_mu_by_state <- function(Mu_true, Mu_hat) {
  sqrt(rowMeans((Mu_hat - Mu_true)^2))
}

assign_states_to_centers <- function(mu_hat, centers) {
  row_means <- rowMeans(mu_hat)
  dist_mat  <- outer(row_means, centers, FUN = function(a, b) abs(a - b))
  order(apply(dist_mat, 2, which.min))
}

# ==============================================================================
# fit_and_select_penmu()
# Ottimizzazione congiunta su griglia 2D (rho x lambda_mu) via BIC.
# ==============================================================================
fit_and_select_penmu <- function(
    K, n, p, X,
    lambda_vec,
    lambda_mu_vec,
    method,
    mu_type,
    centers,
    C       = 1,
    iterMax = 3e2,
    err     = 1e-06,
    traceEM = F
) {
  lambda_adj <- if (method == "hubs.w") C * lambda_vec else lambda_vec

  nl   <- length(lambda_adj)
  nlm  <- length(lambda_mu_vec)

  # Griglia 2D: tutte le combinazioni (rho, lambda_mu)
  grid <- expand.grid(rho_idx = seq_len(nl), lmu_idx = seq_len(nlm))

  fits <- lapply(seq_len(nrow(grid)), function(g) {
    glassoK_penmu(
      K          = K,
      n          = n,
      p          = p,
      X          = X,
      lambda     = lambda_adj[grid$rho_idx[g]],
      method     = method,
      lambda_mu  = lambda_mu_vec[grid$lmu_idx[g]],
      mu_type    = mu_type,
      iterMax    = iterMax,
      err        = err,
      m.err      = 0,
      traceEM    = traceEM
    )
  })

  bic_vec  <- sapply(fits, function(f) f$crit$BIC)
  best_idx <- which.min(bic_vec)
  best     <- fits[[best_idx]]

  # Diagnostico: BIC al bordo della griglia rho?
  best_rho_idx <- grid$rho_idx[best_idx]
  at_boundary  <- as.integer(best_rho_idx == 1 || best_rho_idx == nl)

  state_order  <- assign_states_to_centers(best$mu, centers)
  Theta_ord    <- best$Theta[state_order]
  gamma_ord    <- best$gamma[state_order, state_order]
  mu_ord       <- best$mu[state_order, , drop = FALSE]
  rownames(mu_ord) <- paste0("k", seq_len(K))

  list(
    timetot       = best$timetot,
    iterations    = best$iterations,
    Theta         = Theta_ord,
    post          = best$post,
    gamma         = gamma_ord,
    mu            = mu_ord,
    bic_vec       = bic_vec,
    best_idx      = best_idx,
    at_boundary   = at_boundary,
    best_rho      = lambda_adj[grid$rho_idx[best_idx]],
    best_lambda_mu = lambda_mu_vec[grid$lmu_idx[best_idx]]
  )
}

# ==============================================================================
# WORKBOOK
# ==============================================================================

wb <- createWorkbook()

# ==============================================================================
# MAIN LOOP
# ==============================================================================
grid_rows <- c(1:4, 11:14)
for (i in grid_rows) {
  
  print(i)

  n     <- param_grid$n[i]
  p     <- param_grid$p[i]
  C     <- param_grid$C[i]
  nhubs <- unlist(param_grid[i, paste0("nhub", seq_len(K))])

  time0 <- Sys.time()

  out <- foreach(b = seq_len(B)) %dopar% {

    set.seed(8693)  # struttura grafo: stessa per tutte le repliche

    # ----------------------------------------------------------------
    # Costruzione Mu_true
    # ----------------------------------------------------------------
    Mu_true <- switch(
      mu_type,
      "constant" = {
        mat <- do.call(rbind, lapply(seq_len(K), function(k) rep(centers[k], p)))
        rownames(mat) <- paste0("k", seq_len(K)); mat
      },
      "variable" = {
        mat <- do.call(rbind, lapply(seq_len(K), function(k)
          centers[k] + rnorm(p, 0, 1)))
        rownames(mat) <- paste0("k", seq_len(K)); mat
      },
      "sparse" = {
        s           <- 20
        active_vars <- sample(seq_len(p), s)
        mat         <- matrix(0, K, p)
        rownames(mat) <- paste0("k", seq_len(K))
        for (k in seq_len(K)) mat[k, active_vars] <- centers[k]
        mat
      },
      "sparse&var" = {
        s           <- 20
        active_vars <- sample(seq_len(p), s)
        mat         <- matrix(0, K, p)
        rownames(mat) <- paste0("k", seq_len(K))
        for (k in seq_len(K)) mat[k, active_vars] <- centers[k] + rnorm(s, 0, 1)
        mat
      },
      stop(paste("Unknown mu_type:", mu_type))
    )
    Mu_true <- Mu_true[order(centers), , drop = FALSE]

    # ----------------------------------------------------------------
    # Strutture grafiche vere
    # ----------------------------------------------------------------
    scen_list  <- lapply(seq_len(K), function(k)
      simulate_scenario_i(p, nhubs[k], hub_prob, non_hub_prob))
    adj_matrix <- lapply(seq_len(K), function(k) scen_list[[k]]$A)
    hub_nodes  <- lapply(seq_len(K), function(k) scen_list[[k]]$hub_nodes)
    Theta_true <- lapply(seq_len(K), function(k)
      generate_theta_from_adjacency(adj_matrix[[k]]))
    Sigma_true <- lapply(seq_len(K), function(k) solve(Theta_true[[k]]))

    # ----------------------------------------------------------------
    # Simulazione catena di Markov + dati
    # ----------------------------------------------------------------
    set.seed(b)
    print(b)

    delta <- rep(1 / K, K)
    gamma <- switch(
      as.character(K),
      "2" = matrix(c(0.9, 0.1, 0.1, 0.9), K, K, byrow = TRUE),
      "3" = matrix(c(0.8, 0.1, 0.1,
                     0.1, 0.8, 0.1,
                     0.1, 0.1, 0.8), K, K, byrow = TRUE)
    )
    States <- paste0("k", seq_len(K))
    mc_obj <- new("markovchain",
                  states = States,
                  transitionMatrix = gamma,
                  name = "HMM")
    MC_sim <- markovchain::rmarkovchain(
      n          = n - 1,
      object     = mc_obj,
      t0         = sample(States, 1, prob = delta),
      include.t0 = TRUE,
      what       = "vector"
    )
    for (k in seq_len(K)) MC_sim[MC_sim == paste0("k", k)] <- k
    MC_sim <- as.numeric(MC_sim)


    X <- matrix(NA, n, p)
    for (k in seq_len(K)) {
      X_k <- mvtnorm::rmvnorm(sum(MC_sim == k), Mu_true[k, ], Sigma_true[[k]])
      X[MC_sim == k, ] <- sweep(scale(X_k), 2, colMeans(X_k), "+") # Mu_true[k, ]
    }

    # ----------------------------------------------------------------
    # Fit con penalizzazione su µ (griglia 2D rho x lambda_mu)
    # ----------------------------------------------------------------
    glasso_fit <- fit_and_select_penmu(
      K, n, p, X,
      lambda_vec    = lambda_rho,
      lambda_mu_vec = lambda_mu_grid,
      method        = "glasso",
      mu_type       = mu_type,
      centers       = centers,
      C             = C,
      iterMax       = iterMax
    )
    ada_glasso_fit <- fit_and_select_penmu(
      K, n, p, X,
      lambda_vec    = lambda_rho,
      lambda_mu_vec = lambda_mu_grid,
      method        = "adaptive",
      mu_type       = mu_type,
      centers       = centers,
      C             = C,
      iterMax       = iterMax
    )
    hw_glasso_fit <- fit_and_select_penmu(
      K, n, p, X,
      lambda_vec    = lambda_rho,
      lambda_mu_vec = lambda_mu_grid,
      method        = "hubs.w",
      mu_type       = mu_type,
      centers       = centers,
      C             = C,
      iterMax       = iterMax
    )

    list(
      hub_nodes          = hub_nodes,
      Theta_true         = Theta_true,
      Theta_glasso       = glasso_fit$Theta,
      Theta_ada_glasso   = ada_glasso_fit$Theta,
      Theta_hw_glasso    = hw_glasso_fit$Theta,
      post_glasso        = glasso_fit$post,
      post_ada_glasso    = ada_glasso_fit$post,
      post_hw_glasso     = hw_glasso_fit$post,
      gamma_true         = gamma,
      gamma_glasso       = glasso_fit$gamma,
      gamma_ada_glasso   = ada_glasso_fit$gamma,
      gamma_hw_glasso    = hw_glasso_fit$gamma,
      mu_glasso          = glasso_fit$mu,
      mu_ada_glasso      = ada_glasso_fit$mu,
      mu_hw_glasso       = hw_glasso_fit$mu,
      # lambda_mu selezionato dal BIC per ogni metodo
      lmu_glasso         = glasso_fit$best_lambda_mu,
      lmu_ada_glasso     = ada_glasso_fit$best_lambda_mu,
      lmu_hw_glasso      = hw_glasso_fit$best_lambda_mu,
      idx_bic_hw         = hw_glasso_fit$at_boundary,
      lambda_sel_hw      = hw_glasso_fit$best_idx,
      Mu_true            = Mu_true,
      Sigma_true         = Sigma_true,
      timetot_glasso     = glasso_fit$timetot,
      timetot_ada_glasso = ada_glasso_fit$timetot,
      timetot_hw_glasso  = hw_glasso_fit$timetot,
      iterations_glasso  = glasso_fit$iterations,
      iterations_ada_glasso  = ada_glasso_fit$iterations,
      iterations_hw_glasso  = hw_glasso_fit$iterations
    )
  } # fine foreach

  # ==========================================================================
  # PERFORMANCE EVALUATION  (identica a Main3_HM_rev.R)
  # ==========================================================================

  methods      <- c("glasso", "ada_glasso", "hw_glasso")
  metric_names <- c("TPR","TNR","Tot_Est_edges","Tot_Est_edges/Tot_true_edges",
                    "F_norm","Hub_nodes","Non-hub_nodes","Hub_edges")

  res_list <- lapply(seq_len(K), function(k)
    array(NA, dim = c(B, length(metric_names), length(methods)),
          dimnames = list(NULL, metric_names, methods)))

  mu_res <- array(NA, dim = c(B, K, length(methods)),
                  dimnames = list(NULL, NULL, methods))

  # Array aggiuntivo: lambda_mu selezionato per ogni replica e metodo
  lmu_res <- timetot_res <- iterations_res <- array(NA, dim = c(B, length(methods)),
                   dimnames = list(NULL, methods))
  
  # order the states
  for (b in 1:B) {
    for (m in seq_along(methods)) {
      state_order <- order(out[[b]][[paste0("mu_", methods[m])]][,1])
      out[[b]][[paste0("mu_", methods[m])]] <- out[[b]][[paste0("mu_", methods[m])]][state_order,]
      out[[b]][[paste0("Theta_", methods[m])]] <- out[[b]][[paste0("Theta_", methods[m])]][state_order]
    }
  }
  
  
  # state_order  <- assign_states_to_centers(best$mu, centers)
  # Theta_ord    <- best$Theta[state_order]
  # gamma_ord    <- best$gamma[state_order, state_order]
  # mu_ord       <- best$mu[state_order, , drop = FALSE]
  # rownames(mu_ord) <- paste0("k", seq_len(K))
  

  for (b in seq_len(B)) {
    for (k in seq_len(K)) {
      Dk <- diag(sqrt(diag(out[[b]]$Sigma_true[[k]])))
      hub_k            <- out[[b]]$hub_nodes[[k]]
      true_hub_edges_k <- sum(out[[b]]$Theta_true[[k]][hub_k, -hub_k] != 0)
      for (m in seq_along(methods)) {
        Theta_est_k <- out[[b]][[paste0("Theta_", methods[m])]][[k]]
        res_list[[k]][b, , m] <- calculate_state_performance(
          Theta          = Dk %*% out[[b]]$Theta_true[[k]] %*% Dk, # out[[b]]$Theta_true[[k]], 
          Theta_est      = Theta_est_k,
          hub_nodes      = hub_k,
          p              = p,
          true_hub_edges = true_hub_edges_k
        )
      }
    }
    Mu_true_b <- out[[b]]$Mu_true
    for (m in seq_along(methods)) {
      mu_hat        <- out[[b]][[paste0("mu_", methods[m])]]
      mu_res[b, , m] <- rmse_mu_by_state(Mu_true_b, mu_hat)
      lmu_res[b, m]  <- out[[b]][[paste0("lmu_", methods[m])]]
      # timetot_res[b, m]  <- out[[b]][[paste0("timetot_", methods[m])]]
      # iterations_res[b, m]  <- out[[b]][[paste0("iterations_", methods[m])]]
    }
  }

  # -- Summaries -----------------------------------------------------------
  format_median_q <- function(arr) {
    med <- apply(arr, c(2, 3), median)
    q10 <- apply(arr, c(2, 3), quantile, probs = 0.1)
    q90 <- apply(arr, c(2, 3), quantile, probs = 0.9)
    mat <- matrix(
      paste0(round(med, 3), " (", round(q10, 3), ",", round(q90, 3), ")"),
      nrow = nrow(med), byrow = FALSE)
    rownames(mat) <- rownames(med); colnames(mat) <- colnames(med)
    mat
  }

  final_res <- lapply(res_list, format_median_q)

  med_mu <- apply(mu_res, c(2, 3), median)
  q10_mu <- apply(mu_res, c(2, 3), quantile, probs = 0.1)
  q90_mu <- apply(mu_res, c(2, 3), quantile, probs = 0.9)
  final_res_mu <- matrix(
    paste0(round(med_mu, 13), " (", round(q10_mu, 13), ",", round(q90_mu, 13), ")"),
    nrow = nrow(med_mu), byrow = FALSE)
  colnames(final_res_mu) <- colnames(med_mu)

  # Summary lambda_mu selezionato
  med_lmu <- apply(lmu_res, 2, median)
  q10_lmu <- apply(lmu_res, 2, quantile, probs = 0.1)
  q90_lmu <- apply(lmu_res, 2, quantile, probs = 0.9)
  final_lmu <- matrix(
    paste0(round(med_lmu, 4), " (", round(q10_lmu, 4), ",", round(q90_lmu, 4), ")"),
    nrow = 1)
  colnames(final_lmu) <- methods
  
  # Summary tempo e iterazioni per l'EM
  med_timetot <- apply(timetot_res, 2, median)
  q10_timetot <- apply(timetot_res, 2, quantile, probs = 0.1)
  q90_timetot <- apply(timetot_res, 2, quantile, probs = 0.9)
  final_timetot <- matrix(
    paste0(round(med_timetot, 4), " (", round(q10_timetot, 4), ",", round(q90_timetot, 4), ")"),
    nrow = 1)
  colnames(final_timetot) <- methods
  
  # Summary iterazioni per l'EM
  med_iterations <- apply(iterations_res, 2, median)
  q10_iterations <- apply(iterations_res, 2, quantile, probs = 0.1)
  q90_iterations <- apply(iterations_res, 2, quantile, probs = 0.9)
  final_iterations <- matrix(
    paste0(round(med_iterations, 4), " (", round(q10_iterations, 4), ",", round(q90_iterations, 4), ")"),
    nrow = 1)
  colnames(final_iterations) <- methods
  

  time1    <- Sys.time()
  time_tot <- time1 - time0

  # ==========================================================================
  # WRITE TO EXCEL
  # ==========================================================================

  ws_name <- paste0("n=", n, "_p=", p, "_nhubs=", paste(nhubs, collapse = ","))
  addWorksheet(wb, ws_name)
  n_metrics <- nrow(final_res[[1]])

  for (k in seq_len(K)) {
    row_start <- (k - 1) * (n_metrics + 3) + 1
    writeData(wb, ws_name,
              paste0("Final Results K = ", k, " - Median (q10, q90)"),
              startCol = 3, startRow = row_start)
    writeData(wb, ws_name, final_res[[k]],
              startCol = 3, startRow = row_start + 1,
              colNames = TRUE, rowNames = TRUE)
  }

  mu_col_start <- ncol(final_res[[1]]) + 5
  writeData(wb, ws_name, "Final Results - Mu RMSE, median (q10, q90)",
            startCol = mu_col_start, startRow = 1)
  writeData(wb, ws_name, final_res_mu,
            startCol = mu_col_start, startRow = 2,
            colNames = TRUE, rowNames = TRUE)

  # Riga extra: lambda_mu selezionato dal BIC
  lmu_col_start <- mu_col_start
  lmu_row_start <- K + 5
  writeData(wb, ws_name, "Selected lambda_mu - Median (q10, q90)",
            startCol = lmu_col_start, startRow = lmu_row_start)
  writeData(wb, ws_name, final_lmu,
            startCol = lmu_col_start, startRow = lmu_row_start + 1,
            colNames = TRUE, rowNames = FALSE)

  # ==========================================================================
  # SAVE .RData
  # ==========================================================================

  nhubs_str <- paste(nhubs, collapse = "")
  centr_str <- paste(centers, collapse = "")

  save.image(file = paste0(
    "results_penmu_n", n, "_p", p, "_B", B,
    "_nhub", nhubs_str, "_", Scenario,
    "mu", centr_str, "_", mu_type, ".RData"
  ))

} # fine loop param_grid

# ==============================================================================
# SAVE WORKBOOK
# ==============================================================================

centr_str <- paste(centers, collapse = "")
saveWorkbook(
  wb,
  paste0("SimHM_penmu_", K, "K", Scenario,
         "_Sim", B, "mu", centr_str, "_", mu_type, ".xlsx"),
  overwrite = TRUE
)

parallel::stopCluster(cl)


# ==============================================================================
# list to latex table
source("list_to_tex.R")

for(k in 1:K) {
  colnames(final_res[[k]]) <- c("glasso", "ada.glasso", "hw.glasso")
  rownames(final_res[[k]]) <- c("TPR", "TNR", "Est. edges", "Est. edges/True edges", "Frobenius", 
                                "% of correct hub nodes", "% of correct non-hub nodes", "% of correct hub edges")
  }


latex_code <- latex_table_from_list(
  x = final_res,
  scenario_labels = c(rep(paste0("T = ", n, ", D = ", p), K)),
  state_labels = c(paste0("State ", 1:K, " (", nhubs, ")")),
  digits = 3,
  caption = "Simulation results by scenario and state",
  label = "tab:simulation_results",
  out_file = "simulation_results_table.tex"
)

cat(latex_code)


#####################
#####################
#####################
# Plot the true networks
lib   <- "/media/luca-merlo/Windows/LUCA/Ricerca R/Abbas khalili/Abbas_BF/Abbas/HMhubs/Scripts/sim/principal/no_high_dim/with_mu_est/"
setwd(lib)
source("/media/luca-merlo/Windows/LUCA/Ricerca R/Abbas khalili/Abbas_BF/Abbas/HMhubs/Scripts/real_data/utils.R")

library(igraph)
library(qgraph)

for (k in seq_len(K)) {
  
  g <- graph_from_adjacency_matrix(Theta_true[[k]] != 0,
                                   mode = "upper",
                                   weighted = TRUE,
                                   diag = FALSE)
  
  e <- as_edgelist(g)
  df.e <- as.data.frame(cbind(e, E(g)$weight))
  edgecolor <- sapply(1:nrow(e), function(i) any(hub_nodes[[k]] %in% e[i,]))
  edgecolor <- ifelse(edgecolor == T, "#AA4499", "#000000")

  postscript(paste0("sim_graph_p", p,  "_nhub", nhubs_str, "_", Scenario, "_k", k, ".eps"), width = 1010, height = 1010) # , width = 980, height = 1010
  qgraph(df.e, 
         mar = c(1, 1, 1, 1),
         layout = "spring",
         fade = F,
         directed = F,
         # labels = labels_fig,
         label.cex = 1,
         label.color = 'black',
         label.prop = 1.6,
         repulsion = 0.85,
         legend = F,
         legend.mode = "style2",
         legend.cex = .75,
         groups = list("Hubs" = hub_nodes[[k]]),
         color = "#FFB000",
         edge.color = edgecolor
         # nodeNames = labels_fig
  )
  dev.off()
}
