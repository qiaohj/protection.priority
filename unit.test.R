library(testthat)
asdfasdf
test_that("Scenario 1: Base logic and absolute endemics calculation", {
  # Mock data: 3 cells (A, B, C), 3 species (Sp1, Sp2, Sp3)
  # Sp1 is widespread globally; Sp2 is only in B; Sp3 is only in C
  mat_data <- matrix(c(
    1, 0, 0,  # A only has widespread Sp1
    1, 1, 0,  # B has Sp1 and endemic Sp2
    1, 0, 1   # C has Sp1 and endemic Sp3
  ), nrow = 3, byrow = TRUE, dimnames = list(c("A", "B", "C"), c("Sp1", "Sp2", "Sp3")))
  
  dgg_matrix <- Matrix(mat_data, sparse = TRUE)
  adj_list <- list(A = "B", B = c("A", "C"), C = "B") # A-B-C form a line
  
  # Execute the algorithm, looking for an area of N=1
  res <- find_critical_region(dgg_matrix, adj_list, N = 1, K = 1)
  
  # Both B and C have endemics, but since B is in the middle, 
  # its smoothed score (B+A+C) will be greater than C(C+B) or A(A+B).
  # Therefore, the seed point must be B.
  expect_equal(res$critical_cells, "B")
  
  # Check score calculation: If extinct in B, Sp1 loses 1/3, Sp2 loses 1/1 (extinct), Sp3 loses 0/1.
  # Total score should be 1/3 + 1 = 1.333333
  expect_equal(res$impact_score, 1 + 1/3, tolerance = 1e-5)
})

test_that("Scenario 2: Beam Search overcomes Local Optimum Trap", {
  # Build network structure: Center A branches out. Branch 1: A-B-D; Branch 2: A-C-E
  adj_list <- list(
    A = c("B", "C"),
    B = c("A", "D"),
    C = c("A", "E"),
    D = "B",
    E = "C"
  )
  
  # Cleverly design species distribution:
  # Sp_A (Endemic to A) -> Ensure A is the absolute highest-scoring starting point
  # Sp_B (Endemic to B) -> Make B look very tempting (short-term gain)
  # Sp_C (Distributed in C and 10 fake cells) -> C looks mediocre
  # Sp_E1, Sp_E2, Sp_E3 (All strictly endemic to E) -> E is the ultimate treasure, but hidden behind C
  
  mat_data <- matrix(0, nrow = 5, ncol = 6, 
                     dimnames = list(c("A", "B", "C", "D", "E"), 
                                     c("Sp_A", "Sp_B", "Sp_C", "Sp_E1", "Sp_E2", "Sp_E3")))
  
  mat_data["A", "Sp_A"] <- 1
  mat_data["B", "Sp_B"] <- 1
  mat_data["C", "Sp_C"] <- 1
  mat_data["E", c("Sp_E1", "Sp_E2", "Sp_E3")] <- 1
  
  # To avoid changing the code, we insert 9 rows of useless isolated cells to dilute Sp_C's weight
  fake_cells <- matrix(0, nrow = 9, ncol = 6, dimnames = list(paste0("F", 1:9), colnames(mat_data)))
  fake_cells[, "Sp_C"] <- 1
  
  full_mat <- rbind(mat_data, fake_cells)
  dgg_matrix <- Matrix(full_mat, sparse = TRUE)
  
  # Test 2.1: Traditional greedy algorithm (K=1). 
  # After reaching A, it compares B and C, finds B better, and goes into the B-D dead end.
  res_greedy <- find_critical_region(dgg_matrix, adj_list, N = 3, K = 1)
  expect_true(all(c("A", "B") %in% res_greedy$critical_cells)) # It will definitely choose B
  
  # Test 2.2: Beam search algorithm (K=2). 
  # After reaching A, it keeps both A-B and A-C.
  # In the next step, A-B can only go to D (worthless), while A-C goes to E (huge treasure). 
  # It will decisively abandon A-B-D and choose A-C-E.
  res_beam <- find_critical_region(dgg_matrix, adj_list, N = 3, K = 2)
  
  # Verify the magic: The algorithm successfully bypassed the valley (C) and captured E!
  expect_equal(res_beam$critical_cells, c("A", "C", "E")) 
  
  # Verify the score: The extinction equivalent of A-C-E should be:
  # Sp_A(1) + Sp_C(0.1) + Sp_E1(1) + Sp_E2(1) + Sp_E3(1) = 4.1
  expect_equal(res_beam$impact_score, 4.1, tolerance = 1e-5)
})

test_that("Scenario 3: Parameter N strictly controls area size", {
  # Build a linear network of 5 cells A-B-C-D-E
  adj_list <- list(A="B", B=c("A","C"), C=c("B","D"), D=c("C","E"), E="D")
  
  # Generate a diagonal matrix, meaning each cell has exactly 1 unique endemic species
  mat_data <- diag(1, 5, 5) 
  rownames(mat_data) <- c("A", "B", "C", "D", "E")
  dgg_matrix <- Matrix(mat_data, sparse = TRUE)
  
  # Set N to 2 and 4 respectively
  res_n2 <- find_critical_region(dgg_matrix, adj_list, N = 2, K = 3)
  res_n4 <- find_critical_region(dgg_matrix, adj_list, N = 4, K = 3)
  
  # Verify if the number of output cells strictly matches parameter N
  expect_equal(length(res_n2$critical_cells), 2)
  expect_equal(length(res_n4$critical_cells), 4)
})