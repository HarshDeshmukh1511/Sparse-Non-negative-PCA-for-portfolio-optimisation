library(readxl)
library(dplyr)
library(writexl)

# Load data
directory <- "D:/Project"
file_path <- file.path(directory, "DATA 2017.xlsx")
raw_data <- read_excel(file_path)
X <- as.matrix(raw_data)

# Handling missing and infinite values
X[!is.finite(X)] <- NA # Replace infinite values with NA
X <- na.omit(X)        # Remove rows with NA values

# Define EM Sparse PCA function
em_sparse_pca <- function(X, K, epsilon) {
  D <- ncol(X)
  
  # Step 1: Initialize w to the first principal component of X
  pca <- prcomp(X, center = FALSE, scale. = FALSE)
  w <- pca$rotation[, 1]  # First principal component
  
  t <- 1
  
  repeat {
    # Step 2: Compute y = Xw(t)
    y <- X %*% w
    
    # Step 3: Compute w* = t(X) %*% y / t(y) %*% y
    w_star <- t(X) %*% y / as.numeric(t(y) %*% y)
    
    # Step 4: Sort elements |w*_i| in descending order
    s <- abs(w_star)
    sorting_indices <- order(-s)
    
    # Step 5: Initialize w(t+1) to zero
    w_t_plus_1 <- rep(0, D)
    
    # Step 6: Update w(t+1) with top-K elements
    for (k in 1:K) {
      w_t_plus_1[sorting_indices[k]] <- w_star[sorting_indices[k]]
    }
    
    # Step 8: Normalize and update w
    w_t_plus_1 <- w_t_plus_1 / sqrt(sum(w_t_plus_1^2))
    
    # Step 9: Check for convergence
    inner_product <- sum(w_t_plus_1 * w)
    
    if (!is.na(inner_product) && inner_product > 1 - epsilon) {
      break
    }
    
    w <- w_t_plus_1
    t <- t + 1
    
    if (t > 100) {  # Add a maximum iteration limit to prevent infinite loops
      cat("Reached maximum iterations\n")
      break
    }
  }
  return(w)
}

# Define EM Sparse Next function
em_sparse_next <- function(X, K, epsilon, A) {
  D <- ncol(X)
  
  # Step 1: Initialize w randomly
  w <- runif(D, min = 0, max = 1)
  w <- w / sqrt(sum(w^2))
  t <- 1
  
  repeat {
    # Step 2: Compute y = Xw(t)
    y <- X %*% w
    
    # Step 3: Compute w* and apply orthogonal constraint
    w_star <- t(X) %*% y / as.numeric(t(y) %*% y)
    w_star <- w_star - A %*% solve(t(A) %*% A) %*% t(A) %*% w_star
    
    # Step 4: Sort elements |w*_i| in descending order
    s <- abs(w_star)
    sorting_indices <- order(-s)
    
    # Step 5: Initialize w(t+1) to zero
    w_t_plus_1 <- rep(0, D)
    
    # Step 6: Update w(t+1) with top-K elements
    for (k in 1:K) {
      w_t_plus_1[sorting_indices[k]] <- w_star[sorting_indices[k]]
    }
    w_t_plus_1[w_t_plus_1 < 0] <- 0
    
    # Step 8: Normalize and update w
    w_t_plus_1 <- w_t_plus_1 / sqrt(sum(w_t_plus_1^2))
    
    # Step 9: Check for convergence
    inner_product <- sum(w_t_plus_1 * w)
    
    if (!is.na(inner_product) && inner_product > 1 - epsilon) {
      break
    }
    
    w <- w_t_plus_1
    t <- t + 1
    
    if (t > 1000) {  # Add a maximum iteration limit to prevent infinite loops
      cat("Reached maximum iterations\n")
      break
    }
  }
  return(w)
}

# Parameters
K <- 15
epsilon <- 1e-6
set.seed(123)

# Compute the first sparse principal component
w <- em_sparse_pca(X, K, epsilon)
A <- as.matrix(w)

# Compute subsequent sparse principal components
for (i in 2:ncol(X)) {
  cat("Computing component", i, "\n")
  w <- em_sparse_next(X, K, epsilon, A)
  
  # Check for all-zero component
  if (all(w == 0)) {
    cat("Component", i, "is all-zero. Stopping.\n")
    break
  }
  
  A <- cbind(A, w)
}

print(A)
df<-as.data.frame(A)
output_path <- "D:/Project/EigenDecompositionSparse 2017.xlsx"
write.xlsx(df,output_path,rownames = FALSE)
