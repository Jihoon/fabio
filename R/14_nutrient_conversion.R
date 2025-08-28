
library("Matrix")
library("parallel")
library(data.table)
source("R/00_system_variables.R")

# read data ---
sup <- readRDS(file.path(input_dir,"mr_sup_mass.rds"))
use <- readRDS(file.path(input_dir,"mr_use.rds")) 
# Y needs to have loss columns to be consistent with the use matrix and for balancing,
# and then later remove the loss from Y and X
Y <- readRDS(file.path(input_dir_loss,"Y.rds"))  # With loss in Y
io_labels <- fread(file.path(input_dir,"io_labels.csv"))

#### Calorie accounting ----
coeff <- fread("inst/nutrient_coefficients.csv")
io_labels$calorific <- coeff$kcal_per_kg[match(io_labels$item_code, coeff$item_code)]

# convert into calories
sup_e <- mclapply(sup, function(x) {
  out <- t(t(x) * io_labels$calorific)
  return(out)
}, mc.cores = 1)

use_e <- mclapply(use, function(x) {
  out <- x * io_labels$calorific
  return(out)
}, mc.cores = 1)

Y_e <- mclapply(Y, function(x) {
  out <- x * io_labels$calorific
  return(out)
}, mc.cores = 1)

# Store converted variables
saveRDS(sup_e, file.path(output_dir,"calories/sup.rds"))
saveRDS(use_e, file.path(output_dir,"calories/use.rds"))
saveRDS(Y_e, file.path(output_dir,"calories/Y.rds"))


#### Protein accounting ----
coeff_p <- fread("inst/nutrient_coefficients_protein.csv")
io_labels$protein <- coeff_p$protein_per_100g[match(io_labels$item_code, coeff_p$item_code)] * 10 # convert to per kg

# convert into calories
sup_e <- mclapply(sup, function(x) {
  out <- t(t(x) * io_labels$protein)
  return(out)
}, mc.cores = 1)

use_e <- mclapply(use, function(x) {
  out <- x * io_labels$protein
  return(out)
}, mc.cores = 1)

Y_e <- mclapply(Y, function(x) {
  out <- x * io_labels$protein
  return(out)
}, mc.cores = 1)

# Store converted variables
saveRDS(sup_e, file.path(output_dir,"protein/sup.rds"))
saveRDS(use_e, file.path(output_dir,"protein/use.rds"))
saveRDS(Y_e, file.path(output_dir,"protein/Y.rds"))


####  Construct MRIO Table ####
# Specify which account to use
nutri = "calories" # "protein" # 

# Store converted variables
sup_e = readRDS(file.path(output_dir, paste0(nutri, "/sup.rds")))
use_e = readRDS(file.path(output_dir, paste0(nutri, "/use.rds")))
Y_e = readRDS(file.path(output_dir, paste0(nutri, "/Y.rds")))


# Making SUP as a matrix with row shares
# Note: Not yet sure why this becomes physical intermediate transaction matrix.
trans_e <- mclapply(sup_e, function(x) {
  out <- x
  out@x <- out@x / rowSums(out)[(out@i+1)] # industry tech. assumption
  out[!is.finite(out)] <- 0 # See Issue #75
  return(out)
}, mc.cores = 1)

Z_e <- mcmapply(function(x, y) {
  x %*% y
}, x = use_e, y = trans_e, mc.cores = 1)

# Store Z
saveRDS(Z_e, file.path(output_dir, paste0(nutri, "/Z.rds")))


# Rebalance row sums in Z and Y -----------------------------------------
Z_e <- readRDS(file.path(output_dir, paste0(nutri, "/Z.rds")))

regions <- fread("inst/regions_full.csv")[current==TRUE]
items <- fread("inst/items_full.csv")
# Number of commodities
nrcom <- nrow(items)
# Number of regions
n_reg <- nrow(regions)
# Number of final demand categories
n_fd <- ncol(Y_e[[1]])/n_reg


# Rebalance row sums for each year
for(i in seq_along(Z_e)){
  
  # Check whether the row sums of Z_e and Y_e are non-negative
  X <- rowSums(Z_e[[i]]) + rowSums(Y_e[[i]])
  
  for(j in which(X < 0)){
    
    # Debug print
    X_z = sum(Z_e[[i]][j,])
    print(paste("Z_e row sums", X_z))
    
    X_y = sum(Y_e[[i]][j,])
    print(paste("Y_e row sums", X_y))
    
    reg <- j %/% nrcom + 1
    com <- j %% nrcom
    
    # Further debug print
    print(c(i, j)) # coordinate
    print(paste("Before rebalance:", Y_e[[i]][j, n_fd*(reg-1)+1]))
    print(paste(regions[reg, name], items[com, item], X[j]))
    
    # for j-th row of Y_e[[i]], 
    # rebalance it by subtracting the negative sum (X[j]) from reg-th "balancing" column. 
    Y_e[[i]][j, n_fd*(reg-1)+1] <-
      Y_e[[i]][j, n_fd*(reg-1)+1] - X[j]
    
    # Deprecate: old column naming?
    # Y_e[[i]][j, paste0(regions[reg, code], "_balancing")] <-
    #   Y_e[[i]][j, paste0(regions[reg, code], "_balancing")] - X[j]
    
    print(paste("After rebalance:", Y_e[[i]][j, n_fd*(reg-1)+1]))
  }
  
}


# Derive total output X ---------------------------------------------

X_e <- mapply(function(x, y) {
  rowSums(x) + rowSums(y)
}, x = Z_e, y = Y_e)



# Store X, Y, Z variables
saveRDS(Y_e, file.path(output_dir, paste0(nutri, "/Y.rds")))
saveRDS(X_e, file.path(output_dir, paste0(nutri, "/X.rds")))






# Leontief inverse ---

prep_solve <- function(year, Z, X,
                       adj_X = FALSE, adj_A = TRUE, adj_diag = FALSE) {
  
  if(adj_X) {X <- X + 1e-10}
  # index_cotton <- which(names(X) == "c025" & X > 0)
  # X[index_cotton] <- X[index_cotton] + 1e-5
  
  A <- Matrix(0, nrow(Z), ncol(Z))
  idx <- X != 0
  A[, idx] <- t(t(Z[, idx]) / X[idx])
  #A <- Z
  #A@x <- A@x / rep.int(X, diff(A@p))
  
  if(adj_A) {A[A < 0] <- 0}
  
  print(paste("Where diag(A) >=1:", which(diag(A) >= 1)))
  if(adj_diag) {diag(A)[diag(A) >= 1] <- 1 - 1e-7}
  # if(adj_diag) {diag(A)[diag(A) >= 1] <- 1 - 1e-10}
  
  L <- .sparseDiagonal(nrow(A)) - A
  print(paste("Determinant of L = ", det(L)))
  
  lu(L) # Computes LU decomposition and stores it in L
  
  #tryCatch({
  # L_inv <- solve(L, tol = 0, sparse = TRUE)
  L_inv <- solve(L, tol = .Machine[["double.eps"]], sparse = TRUE)
  #}, error=function(e){cat("ERROR in ", year, "\n")})
  
  
  #L_inv[L_inv<0] <- 0
  
  return(L_inv)
}


years_singular <- years #c(1987, 1990, 1992, 1993, 1994, 1995, 1996, 1997, 1998, 1999, 2006, 2007, 2011)
# years_singular_losses <- c(1990, 1992, 1993, 1994, 1995, 1996, 1997, 1998, 1999, 2006, 2007, 2010, 2011, 2019)

Z <- readRDS(file.path(output_dir, paste0(nutri, "/Z.rds")))
Y <- readRDS(file.path(output_dir, paste0(nutri, "/Y.rds")))
X <- readRDS(file.path(output_dir, paste0(nutri, "/X.rds")))


#year <- 2020
for(year in years){
  
  skip_to_next <- FALSE
  
  tryCatch(
    {
      adjust <- ifelse(year %in% years_singular, TRUE, FALSE)
      
      L <- prep_solve(year = year, Z = Z[[as.character(year)]],
                      X = X[, as.character(year)], adj_diag = adjust) #, adj_X = adjust)
      
      L[L<0] <- 0
      
      saveRDS(L, file.path(output_dir, nutri, paste0(year, "_L.rds")))
      # saveRDS(L, paste0(output_dir,"/", nutri, "/", year, "_L.rds"))
    }, 
    error=function(e){
      skip_to_next <<- TRUE
      message("Here's the original error message:")
      message(conditionMessage(e))
    }
  )
  
  if(!skip_to_next){
    cat(paste0("Sucessfully inverted matrix for ", year,".\n"))
  } else { next }
}


## NOTE: The following code block is commented out because it is not needed for the current nutrient accounting, 
##       since the losses are already accounted for in the Y_e and X_e matrices.

# create the losses version of fabio ---

#year <- 2019
for(year in years){

  print(year)

  # remove losses from Y
  Yi <- Y[[as.character(year)]]
  losses <- as.matrix(Yi[, colnames(Yi) == "losses"])
  Yi[, colnames(Yi) == "losses"] <- 0
  Y[[as.character(year)]] <- Yi

  # subtract losses from X
  X[,as.character(year)] <- X[,as.character(year)] - rowSums(losses)

}

saveRDS(X, file.path(output_dir, nutri, "losses/X.rds"))
saveRDS(Y, file.path(output_dir, nutri, "losses/Y.rds"))



# derive L inverse -----------

X = readRDS(file.path(output_dir, nutri, "losses/X.rds"))
Y = readRDS(file.path(output_dir, nutri, "losses/Y.rds"))

years_singular_losses <- years
#year <- 2019
for(year in years){

  skip_to_next <- FALSE

  tryCatch(
    {
      adjust_losses <- ifelse(year %in% years_singular_losses, TRUE, FALSE)
  
      L <- prep_solve(year = year, Z = Z[[as.character(year)]],
                      X = X[, as.character(year)], adj_diag = adjust_losses)
  
      L[L<0] <- 0
  
      saveRDS(L, file.path(output_dir, nutri, paste0("losses/", year, "_L.rds")))

    }, 
    error=function(e){
      skip_to_next <<- TRUE
      message("Here's the original error message:")
      message(conditionMessage(e))
    }
  )
  if(!skip_to_next){
    cat(paste0("Sucessfully inverted matrix for ", year,".\n"))
  } else { next }

}

