library(Matrix)

find_critical_region <- function(dgg_matrix, adj_list, N = 100, K = 5) {
  # 1. Base weight calculation
  # R_i: Total number of cells each species occupies globally
  R_i <- Matrix::colSums(dgg_matrix) 
  W_i <- 1 / R_i
  # WE: Weighted Endemism for each cell (fast sparse matrix multiplication)
  WE <- as.vector(dgg_matrix %*% W_i) 
  names(WE) <- rownames(dgg_matrix)
  
  # 2. Context-aware smoothing to find the seed point
  smooth_WE <- sapply(names(WE), function(cell_id) {
    neighbors <- adj_list[[cell_id]]
    return(unname(WE[cell_id] + sum(WE[neighbors], na.rm = TRUE))) 
  })
  # Find the top-scored cell after smoothing as the seed
  seed_id <- names(sort(smooth_WE, decreasing = TRUE)[1])
  
  # 3. Beam Search initialization
  Beam <- list(seed_id) 
  
  # Core evaluation function: calculates ecological marginal loss (extinction equivalent)
  evaluate_patch <- function(patch_cells) {
    sub_mat <- dgg_matrix[patch_cells, , drop = FALSE]
    patch_counts <- Matrix::colSums(sub_mat)
    return(sum(patch_counts / R_i, na.rm = TRUE))
  }
  
  # If N=1, return the seed point directly
  if(N == 1) return(list(critical_cells = seed_id, impact_score = evaluate_patch(seed_id)))
  
  # 4. Growth iteration
  for (step in 2:N) {
    candidates <- list() 
    
    for (current_patch in Beam) {
      # Find the "frontier" (neighbors outside the current patch)
      all_neighbors <- unique(unlist(adj_list[current_patch]))
      frontier <- setdiff(all_neighbors, current_patch)
      
      # Generate new candidate patches
      for (new_cell in frontier) {
        new_patch <- sort(c(current_patch, new_cell)) 
        patch_name <- paste(new_patch, collapse = "-")
        candidates[[patch_name]] <- new_patch
      }
    }
    
    # Evaluate all candidates and sort them
    scores <- sapply(candidates, evaluate_patch)
    # Prune: Keep only the Top K candidates
    top_indices <- order(scores, decreasing = TRUE)[1:min(K, length(scores))]
    Beam <- candidates[top_indices]
  }
  
  # Return the best result
  best_patch <- Beam[[1]]
  best_score <- evaluate_patch(best_patch)
  
  return(list(
    critical_cells = best_patch,
    impact_score = best_score
  ))
}
