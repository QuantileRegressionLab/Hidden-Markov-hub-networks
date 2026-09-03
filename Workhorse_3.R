glassoK <- function(
  K,
  n,
  p,
  X,
  lambda,
  method,
  iterMax = 3e2,
  err = 1e-04,
  m.err = 0,
  traceEM = T
) {
  ## EM initialization ##
  delta.s = runif(K)
  delta.s = delta.s / sum(delta.s) # to ensure the total sum equals 1
  Sigma.s = Theta.s = replicate(K, matrix(0, p, p), simplify = F)
  mu.s = matrix(0, K, p)

  max_attempts <- 1 # Maximum number of attempts
  attempts <- 0
  repeat {
    lk <- kmeans(X, K, nstart = 50)
    lc <- lk$centers
    hmm_init <- markovchainFit(lk$cluster)
    delta.s <- rep(0, K)
    delta.s[lk$cluster[1]] <- 1
    gamma.s <- hmm_init$estimate@transitionMatrix

    # # Condition to check that each cluster has at least 10 observations
    # valid_clusters <- all(sapply(1:K, function(i) sum(lk$cluster == i) >= 10))

    # Condition to check that each cluster has at least p/4 observations
    valid_clusters <- all(sapply(1:K, function(i) {
      sum(lk$cluster == i) >= p / 4
    }))

    if (valid_clusters || attempts >= max_attempts) {
      break
    }

    attempts <- attempts + 1
  }

  for (j in 1:K) {
    mu.s[j, ] <- colMeans(X[lk$cluster == j, ])
    Sigma.s[[j]] <- var(X[lk$cluster == j, ])
    Theta.s[[j]] <- solve(Sigma.s[[j]] + diag(10e-04, p))
  }

  out <- em.glasso(
    Y = X,
    K = K,
    delta = delta.s,
    rho = lambda,
    gamma = gamma.s,
    method = method,
    mu = mu.s,
    Sigma = Sigma.s,
    Theta = Theta.s,
    iterMax = iterMax,
    err = err,
    m.err = m.err,
    traceEM = traceEM
  )

  return(out)
}

greedy_pruning_hubs <- function(
  Theta_list,
  Gamma,
  nk,
  hub_nodes_hw,
  p,
  hub_thresh = 0.2,
  min_overlap_ratio = 0.5
) {
  repeat {
    merged <- FALSE
    K <- length(Theta_list)

    for (i in 1:(K - 1)) {
      for (j in (i + 1):K) {
        h1 <- hub_nodes_hw[[i]]
        h2 <- hub_nodes_hw[[j]]
        overlap_ratio <- length(intersect(h1, h2)) / max(length(h1), length(h2))
        if (setequal(h1, h2) || overlap_ratio >= min_overlap_ratio) {
          # Merge precision matrices
          n1 <- nk[i]
          n2 <- nk[j]
          Theta_merged <- (n1 * Theta_list[[i]] + n2 * Theta_list[[j]]) /
            (n1 + n2)

          # Update Theta_list
          Theta_list[[i]] <- Theta_merged
          Theta_list <- Theta_list[-j]

          # Update nk
          nk[i] <- n1 + n2
          nk <- nk[-j]

          # Update Gamma according to Stadler & Mukherjee
          Gamma[i, ] <- Gamma[i, ] + Gamma[j, ]
          Gamma[, i] <- Gamma[, i] + Gamma[, j]
          Gamma <- Gamma[-j, -j]

          # Renormalize rows
          Gamma <- Gamma / rowSums(Gamma)

          # Update hub_nodes_hw
          new_hubs <- which(rowSums(Theta_merged != 0) - 1 > p * hub_thresh)
          hub_nodes_hw[[i]] <- new_hubs
          hub_nodes_hw <- hub_nodes_hw[-j]

          merged <- TRUE
          break
        }
      }
      if (merged) break
    }

    if (!merged) break
  }

  list(
    Theta_list = Theta_list,
    Gamma = Gamma,
    nk = nk,
    hub_nodes_hw = hub_nodes_hw
  )
}


log_likelihood_glasso <- function(Theta_hat, S) {
  # Calculate the log-determinant of Theta_hat
  log_det_Theta <- determinant(Theta_hat, logarithm = TRUE)$modulus

  # Calculate the trace of S * Theta_hat
  trace_S_Theta <- sum(diag(S %*% Theta_hat))

  # Log-likelihood formula without the constant term
  llk <- log_det_Theta - trace_S_Theta

  return(as.numeric(llk))
}

simulate_scenario_i <- function(p, nhubs, hub_prob = 0.8, non_hub_prob = 0.01) {
  # Initialize adjacency matrix
  A <- matrix(0, nrow = p, ncol = p)

  # Randomly select hub nodes (about p/25 of the nodes)
  hub_nodes <- sample(1:p, size = nhubs, replace = FALSE)

  # Set edges for hub nodes
  for (i in hub_nodes) {
    for (j in 1:p) {
      if (i != j) {
        A[i, j] <- ifelse(runif(1) < hub_prob, 1, 0)
        A[j, i] <- A[i, j] # Symmetric matrix
      }
    }
  }

  # Set edges for non-hub nodes with probability non_hub_prob
  for (i in 1:p) {
    for (j in 1:i) {
      if (!(i %in% hub_nodes || j %in% hub_nodes) && i != j) {
        A[i, j] <- ifelse(runif(1) < non_hub_prob, 1, 0)
        A[j, i] <- A[i, j] # Symmetric matrix
      }
    }
  }

  return(list(A = A, hub_nodes = hub_nodes))
}


generate_theta_from_adjacency <- function(A) {
  # Dimensions of A
  p <- nrow(A)

  # Initialize Omega as a matrix of zeros
  Omega <- matrix(0, nrow = p, ncol = p)

  # Set non-zero elements of Omega corresponding to A
  for (i in 1:p) {
    for (j in 1:i) {
      if (A[i, j] == 1) {
        # Random value between -0.8 to -0.5 or 0.5 to 0.8
        Omega[i, j] <- sample(c(runif(1, -0.8, -0.5), runif(1, 0.5, 0.8)), 1)
        Omega[j, i] <- Omega[i, j] # Make the matrix symmetric
      }
    }
  }

  # Calculate the smallest eigenvalue of Omega
  min_eigenvalue <- min(eigen(Omega)$values)

  # Ensure the matrix is positive definite by adjusting the diagonal
  Theta <- Omega + diag(0.1 - min_eigenvalue, p)

  return(Theta)
}


graph_plot <- function(A, H, n) {
  library(igraph)

  # Create the graph from the adjacency matrix
  g <- graph_from_adjacency_matrix(A, mode = "undirected")

  # Calculate degree centrality for each node
  degree_centrality <- degree(g)

  # Find hub nodes based on degree centrality (nodes with the highest centrality)
  hub_nodes <- order(degree_centrality, decreasing = TRUE)[1:H]

  # Create a vector of node colors
  node_colors <- rep("blue", vcount(g)) # Set all nodes to blue
  node_colors[hub_nodes] <- "red" # Color hub nodes red

  # Define node sizes
  vertex.size <- rep(8, vcount(g)) # Set size for all nodes
  vertex.size[hub_nodes] <- 15 # Increase size for hub nodes

  # Create a vector of labels: only hub nodes will have labels
  vertex.label <- rep("", vcount(g)) # No label for non-hub nodes
  vertex.label[hub_nodes] <- as.character(hub_nodes) # Labels with node numbers for hub nodes

  # Use an initial layout (Fruchterman-Reingold)
  layout <- layout_with_fr(g, niter = 2000)

  # Apply stronger repulsion between hub nodes
  hub_coords <- layout[hub_nodes, ]
  for (i in 1:(length(hub_nodes) - 1)) {
    for (j in (i + 1):length(hub_nodes)) {
      # Calculate distance between hub nodes
      dist <- sqrt(sum((hub_coords[i, ] - hub_coords[j, ])^2))

      # If nodes are too close, manually separate them
      if (dist < 0.3) {
        # Minimum distance threshold
        direction <- (hub_coords[i, ] - hub_coords[j, ]) / dist
        hub_coords[i, ] <- hub_coords[i, ] + 0.3 * direction
        hub_coords[j, ] <- hub_coords[j, ] - 0.3 * direction
      }
    }
  }

  # Update the layout with the new positions of hub nodes
  layout[hub_nodes, ] <- hub_coords

  # Normalize layout to fit the plot area
  layout <- norm_coords(layout, xmin = -1, xmax = 1, ymin = -1, ymax = 1)

  # Set graphic margins
  par(mar = c(1, 1, 2, 1)) # Add space for the title above the plot

  # Draw the graph
  plot(
    g,
    vertex.color = node_colors,
    vertex.size = vertex.size,
    vertex.label = vertex.label,
    layout = layout,
    rescale = FALSE,
    xlim = range(layout[, 1]),
    ylim = range(layout[, 2]),
    main = paste0("N=", n, " p=", nrow(A), " nhubs=", H)
  )
}


weightMat <- function(Theta_est, gamma1 = 1, gamma2 = 1) {
  # Dimensions of the precision matrix
  p <- nrow(Theta_est)

  # Initialize weights matrix W with zeros
  W <- matrix(0, nrow = p, ncol = p)

  # Calculate 1-norm for each row, excluding the diagonal element
  row_norms <- apply(Theta_est, 1, function(x) sum(abs(x)))
  row_norms <- row_norms - diag(Theta_est)

  # Compute the weights
  for (i in 1:p) {
    for (j in 1:p) {
      if (i != j) {
        W[i, j] <- 1 /
          (abs(Theta_est[i, j])^gamma1 * (row_norms[i] * row_norms[j])^gamma2)
      }
    }
  }

  return(W)
}


compute_tpr <- function(Theta_true, Theta_estimated) {
  # Check if the dimensions match
  if (!all(dim(Theta_true) == dim(Theta_estimated))) {
    stop("Theta_true and Theta_estimated must have the same dimensions.")
  }

  # Get the number of nodes (p)
  p <- nrow(Theta_true)

  # Initialize counters for true positives and false negatives
  TP <- 0 # True positives
  FN <- 0 # False negatives

  # Loop through the upper triangular part of the matrices
  for (i in 1:(p - 1)) {
    for (j in (i + 1):p) {
      if (Theta_true[i, j] != 0 && Theta_estimated[i, j] != 0) {
        TP <- TP + 1 # True positive
      } else if (Theta_true[i, j] != 0 && Theta_estimated[i, j] == 0) {
        FN <- FN + 1 # False negative
      }
    }
  }

  # Compute TPR
  TPR <- TP / (TP + FN)

  return(TPR)
}


Graph.performance = function(Theta_est, Theta) {
  p <- dim(Theta)[1]
  true.adj = 1 * (Theta != 0)
  est.A = 1 * (Theta_est != 0)

  TP = sum(true.adj[lower.tri(true.adj)] != 0 & est.A[lower.tri(est.A)] != 0)
  TN = sum(true.adj[lower.tri(true.adj)] == 0 & est.A[lower.tri(est.A)] == 0)
  FP = sum(true.adj[lower.tri(true.adj)] == 0 & est.A[lower.tri(est.A)] != 0)
  FN = sum(true.adj[lower.tri(true.adj)] != 0 & est.A[lower.tri(est.A)] == 0)

  P = sum(true.adj[lower.tri(true.adj)] != 0)
  N = sum(true.adj[lower.tri(true.adj)] == 0)

  tmp = (Theta_est - Theta)^2
  sse = sum(tmp[lower.tri(tmp)])
  # Normalized Frobenius norm, comparable to theoretical rate
  f_norm_comparable <- sqrt(sse / (p * (p - 1) / 2))

  out = c(
    TP / (TP + FN), # TPR
    1 - FP / (FP + TN), # TNR
    sum(est.A[lower.tri(est.A)]), #est_edges
    sum(est.A[lower.tri(est.A)]) / sum(true.adj[lower.tri(true.adj)]),
    f_norm_comparable
  )
  names(out) = c(
    "TPR",
    "TNR",
    "Tot_Est_edges",
    "Tot_edges/True_tot_edges",
    "F_norm"
  )

  return(out)
}


calculate_state_performance <- function(
  Theta,
  Theta_est,
  hub_nodes,
  p,
  true_hub_edges
) {
  # Identify hub nodes for the current estimate
  hub_nodes_est <- which(rowSums(Theta_est != 0) - 1 > p * .1)

  # Calculate all metrics
  c(
    Graph.performance(Theta_est = Theta_est, Theta = Theta),
    100 * mean(hub_nodes %in% hub_nodes_est),
    100 * mean((1:p)[-hub_nodes] %in% (1:p)[-hub_nodes_est]),
    100 * sum(
      Theta_est[hub_nodes, -hub_nodes] != 0 & Theta[hub_nodes, -hub_nodes] != 0
    ) /
      true_hub_edges
  )
}


# Calculate distance between estimated and true regimes
regime_distance <- function(Theta_hat, Theta_true) {
  K_star <- length(Theta_true)
  K <- length(Theta_hat)
  distances <- matrix(0, nrow = K, ncol = K_star)

  for (j in 1:K) {
    for (l in 1:K_star) {
      tmp = (Theta_hat[[j]] - Theta_true[[l]])^2
      distances[j, l] = sum(tmp[lower.tri(tmp)])
    }
  }

  selected_pairs <- integer(K_star)
  remaining_rows <- 1:K
  for (j in 1:K_star) {
    min_idx <- which.min(distances[remaining_rows, j])
    selected_pairs[j] <- remaining_rows[min_idx]
    remaining_rows <- remaining_rows[-min_idx]
  }

  # Extract selected regimes
  return(selected_pairs)
}


check_excluded_regime <- function(excluded_matrices, selected_matrices) {
  to_adjacency <- function(matrix) {
    (abs(matrix) > 0) * 1 # Converts TRUE/FALSE into 0/1
  }

  excluded_adj <- lapply(excluded_matrices, to_adjacency)
  selected_adj <- lapply(selected_matrices, to_adjacency)

  # Distance matrix: rows = excluded, columns = selected
  distances <- sapply(excluded_adj, function(excl_mat) {
    sapply(selected_adj, function(sel_mat) {
      tmp = (excl_mat - sel_mat)^2
      sum(tmp[lower.tri(tmp, diag = FALSE)])
    })
  })

  # Change row and column names to ensure the correct dimensions/orientation
  colnames(distances) <- paste0("Excluded_", seq_along(excluded_matrices))
  rownames(distances) <- paste0("Selected_", seq_along(selected_matrices))

  return(distances)
}
