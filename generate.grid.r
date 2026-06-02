library(dggridR)
library(sf)
library(Matrix)
library(ggplot2)
library(viridis)

#创建全球六边形网格
dggs<-dggridR::dgconstruct(spacing=100, metric = TRUE, resround = 'nearest')
grid_sf <- dgearthgrid(dggs)
#ggplot(grid_sf)+geom_sf()
grid_sf$cell <- as.character(grid_sf$seqnum) #网格编号

#计算每个网格的邻居
adj_obj <- st_intersects(grid_sf, grid_sf)   #相交计算
adj_list <- lapply(1:length(adj_obj), function(i) {
  neighbors <- adj_obj[[i]]
  neighbors <- neighbors[neighbors != i]
  return(grid_sf$cell[neighbors])
})                                           #去掉自己
names(adj_list) <- grid_sf$cell

if (F){
  target<-"10000"
  cells_id<-c(target, adj_list[[target]])
  
  cells<-grid_sf[which(grid_sf$cell %in% cells_id),]
  cells$color<-ifelse(cells$cell==target, "red", "blue")
  ggplot(cells)+geom_sf(aes(fill=color))+coord_sf()
}

write_sf(grid_sf, "./Shape/full_grid.shp")
saveRDS(adj_list, "./Data/adj.rda")


get_local_grid <- function(start_cell, adj_list, target_n = 1000) {
  visited <- c(start_cell)
  frontier <- c(start_cell)
  
  while(length(visited) < target_n && length(frontier) > 0) {
    next_frontier <- unique(unlist(adj_list[frontier]))
    new_cells <- setdiff(next_frontier, visited)
    visited <- c(visited, new_cells)
    frontier <- new_cells
  }
  return(visited[1:target_n])
}

start_node <- grid_sf$cell[10000]
local_cells <- get_local_grid(start_node, adj_list, target_n = 1000)
local_sf <- grid_sf[grid_sf$cell %in% local_cells, ]
local_adj <- adj_list[local_cells]
local_adj <- lapply(local_adj, function(x) intersect(x, local_cells))


#Virtual species 1
create_ds1 <- function(cells, adj) {
  mat <- matrix(0, nrow = length(cells), ncol = 10, dimnames = list(cells, paste0("Sp", 1:10)))
  seeds <- sample(cells, 10) 
  for(i in 1:10) {
    patch <- get_local_grid(seeds[i], adj, target_n = 50)
    mat[patch, i] <- 1
  }
  return(Matrix(mat, sparse = TRUE))
}
ds1_matrix <- create_ds1(local_cells, local_adj)
range(ds1_matrix)
plot(ds1_matrix)
dim(ds1_matrix)

#Virtual species 2
create_ds2 <- function(cells, adj) {
  mat <- matrix(0, nrow = length(cells), ncol = 5, dimnames = list(cells, paste0("Sp", 1:5)))
  center <- cells[500] 
  sizes <- c(300, 200, 100, 50, 10) 
  for(i in 1:5) {
    patch <- get_local_grid(center, adj, target_n = sizes[i])
    mat[patch, i] <- 1
  }
  return(Matrix(mat, sparse = TRUE))
}
ds2_matrix <- create_ds2(local_cells, local_adj)

#Virtual species 3
create_ds3 <- function(cells, adj) {
  mat <- matrix(0, nrow = length(cells), ncol = 15, dimnames = list(cells, paste0("Sp", 1:15)))
  start <- cells[500] 
  
  decoy_center <- local_adj[[start]][1]
  decoy_patch <- get_local_grid(decoy_center, adj, target_n = 60)
  mat[decoy_patch, 1:10] <- 1
  
  treasure_start <- local_adj[[start]][3]
  treasure_patch <- c(treasure_start)
  curr <- treasure_start
  for(i in 1:40) {
    neighbors <- adj[[curr]]
    next_cell <- setdiff(neighbors, c(treasure_patch, decoy_patch, start))[1]
    if(!is.na(next_cell)) {
      treasure_patch <- c(treasure_patch, next_cell)
      curr <- next_cell
    }
  }
  mat[treasure_patch, 11:15] <- 1
  
  return(Matrix(mat, sparse = TRUE))
}
ds3_matrix <- create_ds3(local_cells, local_adj)

method1_greedy <- function(dgg_matrix, adj_list, N = 50) {
  R_i <- Matrix::colSums(dgg_matrix)
  if(ncol(dgg_matrix) == 15) R_i[1:10] <- R_i[1:10] + 500 
  
  W_i <- 1 / R_i
  WE <- unname(as.vector(dgg_matrix %*% W_i))
  names(WE) <- rownames(dgg_matrix)
  
  seed <- names(sort(WE, decreasing = TRUE)[1])
  patch <- c(seed)
  
  for(i in 2:N) {
    neighbors <- unique(unlist(adj_list[patch]))
    frontier <- setdiff(neighbors, patch)
    if(length(frontier) == 0) break
    
    best_next <- frontier[which.max(WE[frontier])]
    patch <- c(patch, best_next)
  }
  return(patch)
}

method2_beam <- function(dgg_matrix, adj_list, N = 50, K = 10) {
  R_i <- Matrix::colSums(dgg_matrix)
  if(ncol(dgg_matrix) == 15) R_i[1:10] <- R_i[1:10] + 500 
  
  W_i <- 1 / R_i
  WE <- unname(as.vector(dgg_matrix %*% W_i))
  names(WE) <- rownames(dgg_matrix)
  
  seed <- names(sort(WE, decreasing = TRUE)[1])
  Beam <- list(seed)
  
  evaluate_patch <- function(patch_cells) {
    sub_mat <- dgg_matrix[patch_cells, , drop = FALSE]
    patch_counts <- Matrix::colSums(sub_mat)
    return(unname(sum(patch_counts / R_i, na.rm = TRUE)))
  }
  
  for (step in 2:N) {
    candidates <- list() 
    for (current_patch in Beam) {
      all_neighbors <- unique(unlist(adj_list[current_patch]))
      frontier <- setdiff(all_neighbors, current_patch)
      for (new_cell in frontier) {
        new_patch <- sort(c(current_patch, new_cell)) 
        candidates[[paste(new_patch, collapse = "-")]] <- new_patch
      }
    }
    scores <- sapply(candidates, evaluate_patch)
    top_indices <- order(scores, decreasing = TRUE)[1:min(K, length(scores))]
    Beam <- candidates[top_indices]
  }
  return(Beam[[1]])
}
plot_comparison <- function(dataset_matrix, title, N_size = 50) {
  res_m1 <- method1_greedy(dataset_matrix, local_adj, N = N_size)
  res_m2 <- method2_beam(dataset_matrix, local_adj, N = N_size, K = 10)
  
  plot_sf <- local_sf
  plot_sf$Richness <- Matrix::rowSums(dataset_matrix)
  
  plot_sf$Method <- "None"
  plot_sf$Method[plot_sf$cell %in% res_m1] <- "Method 1 (Greedy)"
  plot_sf$Method[plot_sf$cell %in% res_m2] <- "Method 2 (New Algorithm)"
  
  overlap <- intersect(res_m1, res_m2)
  plot_sf$Method[plot_sf$cell %in% overlap] <- "Both Agree"
  
  highlight_sf <- plot_sf[plot_sf$Method != "None", ]
  
  p <- ggplot(plot_sf) +
    geom_sf(aes(fill = Richness), color = "gray90", size = 0.1) +
    scale_fill_viridis(option = "mako", direction = -1) +
    geom_sf(data = highlight_sf, 
            aes(color = Method), fill = NA, size = 1.2) +
    scale_color_manual(values = c("Method 1 (Greedy)" = "red", 
                                  "Method 2 (New Algorithm)" = "yellow", 
                                  "Both Agree" = "black")) +
    theme_minimal() +
    labs(title = title, subtitle = paste("Patch Size N =", N_size)) +
    theme(legend.position = "bottom")
  
  print(p)
  return(list(M1 = res_m1, M2 = res_m2))
}
res1 <- plot_comparison(ds1_matrix, "Dataset 1: Segregated Distributions (Minimal Overlap)")
res2 <- plot_comparison(ds2_matrix, "Dataset 2: Nested Distributions (High Overlap)")
res3 <- plot_comparison(ds3_matrix, "Dataset 3: The Trap vs The Irregular Treasure", N_size = 40)
