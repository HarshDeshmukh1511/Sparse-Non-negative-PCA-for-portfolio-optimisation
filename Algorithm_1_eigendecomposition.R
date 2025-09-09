library(readxl)
library(dplyr)
library(Matrix)
#library(writexl)
library(openxlsx)
directory <- "D:/Project"
file_path <- file.path(directory,"DATA 2021.xlsx")
#sheet_name <- excel_sheets(file_path)
#raw_data <- read_excel(file_path)
#X <- as.matrix(raw_data)
compute_first_pc <- function(X, w_init, epsilon) {
  t <- 1
  w_t <- w_init / sqrt(sum(w_init^2))
  
  repeat {
    y <- X %*% w_t
    w_t1 <- t(X) %*% y
    w_t1 <- w_t1 / sqrt(sum(w_t1^2))
    
    if (abs(t(w_t1) %*% w_t) > 1 - epsilon) {
      break
    }
    
    w_t <- w_t1
    t <- t + 1
  }
  
  return(w_t)
}
compute_next_pc <- function(X,w_init,epsilon,W){
  t <- 1
  w_t <- w_init / sqrt(sum(w_init^2))
  
  repeat { 
    y <- X %*% w_t
    w_t1 <- t(X) %*% y
    
    for(i in 1:ncol(W)){
      w_t1 <- w_t1 - t(w_t1)%*%W[,i]*W[,i]
    }
    w_t1 <- w_t1 / sqrt(sum(w_t1^2))
    
    if (abs(t(w_t1) %*% w_t) > 1 - epsilon) {
      break
    }
    
    w_t <- w_t1
    t <- t + 1
  }
  
  A <- cbind(W,w_t)
  return (A)
}

#w_init <- runif(ncol(X))
set.seed(123)
epsilon <- 1e-6

 
  raw_data <- read_excel(file_path)
  X <- as.matrix(raw_data)
  w_init <- runif(ncol(X))
  w <- compute_first_pc(X,w_init,epsilon)
  A <- as.matrix(w)
  d <- ncol(X)
  for(j in 2:d)
  { w_init <- runif(ncol(X))
  A <- compute_next_pc(X,w_init,epsilon,A)
  }
  df <- as.data.frame(A)
  output_path <- "D:/Project/EigenDecomposition 2021.xlsx"
  write.xlsx(df,file = output_path,rownames = FALSE)
  
  print(A)
  



#print(rankMatrix(X))

#print(X)