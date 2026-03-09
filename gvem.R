library(MASS) # For mvrnorm
library(psych) # For Promax rotation
library(tidyverse)

rm(list=ls())
# Development

### Data simulation

simulate_students <- function(N, k, corr = 0.1, seed) {
  set.seed(seed)
  while(TRUE) {
    pop_cov <- diag(k)
    lower_idx <- lower.tri(pop_cov)
    
    # Fill lower triangle with uniform values
    pop_cov[lower_idx] <- runif(sum(lower_idx), corr, corr + 0.2)
    # Mirror to upper triangle to make it symmetric
    pop_cov <- pop_cov + t(pop_cov) - diag(diag(pop_cov))
    
    # Ensure it is positive-definite
    if(!inherits(try(solve(pop_cov), silent = TRUE), "try-error")) {
      break
    }
  }
  
  mu <- rep(0, k)
  theta <- mvrnorm(n = N, mu = mu, Sigma = pop_cov)
  
  # R handles lists of objects natively, but returning a structured list is standard
  return(list(theta = theta, sigma_theta = pop_cov))
}

simulate_items <- function(J, k, within = TRUE, loading_prop = c(0.33, 0.33, 0.34), seed) {
  set.seed(seed)
  param_mat <- matrix(0, nrow = J, ncol = k + 2)
  
  if (within) {
    lc <- as.numeric(rmultinom(1, size = J, prob = loading_prop))
    idx1 <- lc[1]
    idx2 <- lc[1] + lc[2]
    
    row_idx <- 1:J
    # 1-based indexing logic for factors
    f1 <- ((row_idx - 1) %% k) + 1
    f2 <- (row_idx %% k) + 1
    f3 <- ((row_idx + 1) %% k) + 1
    
    if (idx1 > 0) param_mat[cbind(1:idx1, f1[1:idx1])] <- runif(idx1, 1, 2)
    
    if (idx2 > idx1) {
      r2 <- (idx1 + 1):idx2
      param_mat[cbind(r2, f1[r2])] <- runif(length(r2), 1, 2)
      param_mat[cbind(r2, f2[r2])] <- runif(length(r2), 1, 2)
    }
    
    if (J > idx2) {
      r3 <- (idx2 + 1):J
      param_mat[cbind(r3, f1[r3])] <- runif(length(r3), 1, 2)
      param_mat[cbind(r3, f2[r3])] <- runif(length(r3), 1, 2)
      param_mat[cbind(r3, f3[r3])] <- runif(length(r3), 1, 2)
    }
    
  } else {
    row_idx <- 1:J
    f1 <- ((row_idx - 1) %% k) + 1
    for (i in 1:J) {
      param_mat[cbind(i, f1[i])] <- runif(1, 1, 2)
    }
  }
  
  param_mat[, k + 1] <- rnorm(J)
  param_mat[, k + 2] <- rbeta(J, 1, 9)
  
  # Shuffle rows
  param_mat <- param_mat[sample(nrow(param_mat)), ]
  
  return(list(
    a = param_mat[, 1:k], 
    b = param_mat[, k + 1], 
    c = param_mat[, k + 2]
  ))
}

irt_vec <- function(theta, a, b, c_param, type = '3pl') {
  # Standard MIRT probability calculation
  linear_term <- tcrossprod(theta, a) # theta %*% t(a)
  linear_term <- sweep(linear_term, 2, b, "-")
  p_mat <- plogis(linear_term)
  
  if (type == '3pl') {
    c_mat <- matrix(c_param, nrow = nrow(theta), ncol = length(b), byrow = TRUE)
    p_mat <- c_mat + (1 - c_mat) * p_mat
  }
  return(p_mat)
}

generate_binary_response <- function(students, items, type = '3pl', seed) {
  set.seed(seed)
  theta_vec <- students$theta
  a_vec <- items$a
  b_vec <- items$b
  c_vec <- items$c
  
  p_mat <- irt_vec(theta_vec, a_vec, b_vec, c_vec, type = type)
  rand_mat <- matrix(runif(length(p_mat)), nrow = nrow(p_mat), ncol = ncol(p_mat))
  resp_mat <- (rand_mat < p_mat) * 1 # Convert boolean to 0/1 integer
  
  return(resp_mat)
}


# Data sim Pipeline
pipeline.dataSim <- function(N, J, K, Within=T, corr=0.1, loading_prop, type='3pl', seed){
  items <- simulate_items(J, K, Within, loading_prop, seed)
  students <- simulate_students(N, K, corr, seed)
  Y <- generate_binary_response(students, items, type, seed)
  return (
    list(
      items = items,
      students = students,
      resp.mat = Y
    )
  )
}
### GVEM

align_factors <- function(A_true, A_est, Phi_est) {
  K <- ncol(A_true)
  A_aligned <- matrix(0, nrow = nrow(A_est), ncol = K)
  
  # Track the permutations and signs to apply them to Phi later
  perm <- numeric(K)
  signs <- numeric(K)
  
  # Calculate the correlation between true columns and estimated columns
  cor_mat <- cor(A_true, A_est)
  
  for (i in 1:K) {
    # Find the row/col index of the highest absolute correlation
    best_match <- which(abs(cor_mat) == max(abs(cor_mat)), arr.ind = TRUE)[1, ]
    true_k <- best_match[1]
    est_k <- best_match[2]
    
    # Save the mapping and the sign direction
    perm[true_k] <- est_k
    signs[true_k] <- sign(cor_mat[true_k, est_k])
    
    # Map the estimated column to the correct true column and flip sign if needed
    A_aligned[, true_k] <- A_est[, est_k] * signs[true_k]
    
    # Mask out these columns/rows so they aren't matched again
    cor_mat[true_k, ] <- 0
    cor_mat[, est_k] <- 0
  }
  
  # Reorder the rows and columns of the Phi matrix to match the new factor order
  Phi_aligned <- Phi_est[perm, perm]
  
  # Apply the sign flips to the covariance matrix
  sign_mat <- outer(signs, signs)
  Phi_aligned <- Phi_aligned * sign_mat
  
  return(list(
    A_aligned = A_aligned, 
    Phi_aligned = Phi_aligned
  ))
}

## eta function: 
## the xi-transformation that is used in Bayesian parameter estimation 
## to transforms the non-linear logistic function into a tractable form
## eta(x) = (1 / 2x)[exp(x) / (1 + exp(x)) - 0.5]

eta <- function(x) {
  x <- as.matrix(x)
  # plogis is the R equivalent of scipy.special.expit
  eta_val <- (1 / (2 * x)) * (plogis(x) - 0.5)
  eta_val[abs(x) < 0.01] <- 0.125
  return(eta_val)
}

## parameter initiation
init_gvem <- function(Y, K, method = "EFA") {
  N <- nrow(Y)
  J <- ncol(Y)
  
  if (method == "EFA") {
    indic <- matrix(1, nrow = J, ncol = K)
  }
  
  correct_sum <- rowSums(Y)
  p <- colMeans(Y)
  q <- 1 - p
  
  # qnorm = norm.ppf, dnorm = norm.pdf
  quans <- qnorm(p)
  dens <- dnorm(quans)
  sd_val <- sd(correct_sum)
  
  r <- numeric(J)
  for (j in 1:J) {
    x1 <- correct_sum[Y[, j] == 1]
    x0 <- correct_sum[Y[, j] == 0]
    ## point-biserial correlation as the initial guess of the item discrimination
    r[j] <- (mean(x1) - mean(x0)) / (sd_val * dens[j]) * p[j] * q[j]
  }
  # Bound between 0 and 1 to prevent zero division
  r[which(r > 0.999)] <- 0.999
  r[which(r < 0)] <- 0
  
  # initial value for item discrimination matrix A0
  vec <- r / sqrt(1 - r^2)
  A0 <- t(array(1, dim=c(K,1)) %*% vec) * indic # A0 = I.t @ (r / sqrt(1 - r^2)) * I
  # initial value for item difficulty vector B0
  B0 <- qnorm(colMeans(Y)) / r 
  # initial value for item guessing vector C0
  C0 <- runif(J, 0.05, 0.3)
  # theta follows a multivariate normal distribution N(0, I)
  sigma_theta0 <- diag(K)
  theta0 <- matrix(rnorm(N * K), nrow = N, ncol = K)
  
  # the logit: B0- theta0 @ A0.t
  eps0 <- array(1, N) %*% t(B0) - theta0%*%t(A0)
  
  return(list(A0 = A0, B0 = B0, C0 = C0, eps0 = eps0, sigma_theta0 = sigma_theta0))
}

# this is my initial implementation
# gvem.py <- function(Y, old_A, old_B, old_eps, old_sigma_theta, confirmatory = FALSE) {
  N <- nrow(Y)
  J <- ncol(Y)
  K <- ncol(old_A)
  
  converged <- FALSE
  epsilon <- 1e-4
  old_eta <- eta(old_eps)
  
  while (!converged) {
    {
      tryCatch({
        # --- E-step ---
        sigma_theta_inv <- solve(old_sigma_theta)
        sigma_t <- array(0, dim = c(N, K, K))
        mu_t <- matrix(0, nrow = N, ncol = K)
        new_eps <- matrix(0, nrow = N, ncol = J)
        
        for (i in 1:N) {
          mu_i_sum <- numeric(K)
          sigma_i_sum <- matrix(0, nrow = K, ncol = K)
          
          for (j in 1:J) {
            mu_i_sum <- mu_i_sum + (2 * old_eta[i, j] * old_B[j] + Y[i, j] - 0.5) * old_A[j, ]
            # %o% is the outer product operator in R
            sigma_i_sum <- sigma_i_sum + old_eta[i, j] * tcrossprod(old_A[j, ])
          }
          
          sigma_t[i, , ] <- solve(sigma_theta_inv + 2 * sigma_i_sum)
          mu_t[i, ] <- sigma_t[i, , ] %*% mu_i_sum
          # Update eps (xi)
          new_eps[i,] <- sqrt(
            old_B^2 -
              2 * old_B * (old_A %*% mu_t[i,]) +
              diag(old_A %*% (sigma_t[i,,] + mu_t[i,] %o% mu_t[i,]) %*% t(old_A))
          )
        }
        new_eta <- eta(new_eps)
        
        # --- M-step ---
        new_A <- matrix(0, nrow = J, ncol = K)
        new_B <- matrix(0, nrow = J, ncol = 1)
        
        for (j in 1:J) {
          a_j_term1 <- matrix(0, nrow = K, ncol = K)
          a_j_term2 <- numeric(K)
          b_j_denom <- 0.0
          b_j_numer <- 0.0
          
          for (i in 1:N) {
            cov_mu <- sigma_t[i, , ] + (mu_t[i, ] %o% mu_t[i, ])
            a_j_term1 <- a_j_term1 + new_eta[i, j] * cov_mu
            a_j_term2 <- a_j_term2 + (Y[i, j] - 0.5 + 2 * old_B[j] * new_eta[i, j]) * mu_t[i, ]
            
            b_j_numer <- b_j_numer + (0.5 - Y[i, j]) + 2 * new_eta[i, j] * sum(old_A[j, ] * mu_t[i, ])
            b_j_denom <- b_j_denom + 2 * new_eta[i, j]
          }
          
          new_B[j, 1] <- b_j_numer / b_j_denom
          new_A[j, ] <- solve(a_j_term1) %*% a_j_term2/2
        }
        
        
        # Convergence check
        diff_A <- sqrt(sum((new_A - old_A)^2))
        diff_B <- sqrt(sum((new_B - old_B)^2))
        
        if (diff_A + diff_B < epsilon) {
          converged <- TRUE
        }
        
        old_A <- new_A; old_B <- new_B; old_eta <- new_eta; old_eps <- new_eps
      }, error=function(e){cat("ERROR :", conditionMessage(e), "\n")})
    }
   
  }
  
  return(list(
    A_hat = old_A, 
    B_hat = old_B, 
    mu_t = mu_t, 
    sigma_t = sigma_t, 
    eps_hat = old_eps
  ))
}

# this is the implementation from paper
gvem <- function(Y, old_A, old_B, old_eps, old_sigma_theta) {
  N <- nrow(Y)
  J <- ncol(Y)
  K <- ncol(old_A)
  
  converged <- FALSE
  epsilon <- 1e-4
  old_eta <- eta(old_eps)
  
  while (!converged) {
    {
      tryCatch({
        # --- E-step ---
        sigma_t <- array(0, dim = c(K, K, N))
        mu_t <- matrix(0, nrow = K, ncol = N)
        new_eps <- matrix(0, nrow = N, ncol = J)
        
        for (i in 1:N) {
          mu_i_sum <- numeric(K)
          sigma_i_sum <- matrix(0, nrow = K, ncol = K)
          
          for (j in 1:J) {
            mu_i_sum <- mu_i_sum + (2 * old_eta[i, j] * old_B[j] + Y[i, j] - 0.5) * old_A[j, ]
            sigma_i_sum <- sigma_i_sum + old_eta[i, j] * (old_A[j, ] %*% t(old_A[j, ]))
          }
          
          # function (8)
          sigma_t[, , i] <- solve(old_sigma_theta + 2 * sigma_i_sum)
          # function (7)
          mu_t[, i] <- sigma_t[, , i] %*% mu_i_sum
          # function (11) Update xi
          new_eps[i,] <- sqrt(old_B^2-2*old_B*(old_A%*%mu_t[,i])+diag(
            old_A%*%(sigma_t[,,i]+mu_t[,i]%*%t(mu_t[,i]))%*%t(old_A))
          )
        }
        
        new_eta <- eta(new_eps)

        
        # --- M-step ---
        new_B <- rep(0, J)
        num <- numeric(J)
        for (i in 1:N){
          num <- num + (0.5 - Y[i,] + 2*new_eta[i,]*(old_A%*%mu_t[,i]))
        }
        # function (10)
        new_B <- num/colSums(2*new_eta)
        
        new_A <- matrix(0, nrow = J, ncol = K)
        for (j in 1:J) {
          a_j_term1 <- matrix(0, nrow = K, ncol = K)
          a_j_term2 <- numeric(K)

          for (i in 1:N) {
            a_j_term1 <- a_j_term1 + new_eta[i, j] * sigma_t[, , i] +  new_eta[i, j] * mu_t[, i] %*% t(mu_t[, i])
            a_j_term2 <- a_j_term2 + (Y[i, j] - 0.5 + 2 * old_B[j] * new_eta[i, j]) * mu_t[, i]
          }
          # function (11)
          new_A[j, ] <- solve(a_j_term1) %*% a_j_term2/2
        }
        
        
        # Convergence check
        diff_A <- sqrt(sum((new_A - old_A)^2))
        diff_B <- sqrt(sum((new_B - old_B)^2))
        
        if (diff_A + diff_B < epsilon) {
          converged <- TRUE
        }
        
        old_A <- new_A; old_B <- new_B; old_eta <- new_eta; old_eps <- new_eps
      }, error=function(e){cat("ERROR :", conditionMessage(e), "\n")})
    }
  }
  
  return(list(
    A_hat = old_A, 
    B_hat = old_B, 
    mu_t = mu_t, 
    sigma_t = sigma_t, 
    eps_hat = old_eps
  ))
}

### Parameter estimation pipeline
pipeline.model <- function(data, K){
  ## get data
  Y <- data$resp.mat; items <- data$items; students <- data$students
  
  ## parameter initiation
  p0 <- init_gvem(Y, K, method='EFA')
  
  ## GVEM Estimation
  phat <- gvem(Y, p0$A0, p0$B0, p0$eps0, p0$sigma_theta0)
  
  ## In EFA workflow, one should use factor rotation (e.g. Promax)
  ## to extra the loading matrix and factor intercorrelation matrix
  fa <- Promax(phat$A_hat)
  A_loading <- unclass(fa$loadings)
  sigma_hat <- fa$Phi
  
  ## Though the latent space is rotationally invariant, the 
  ## rotation is performed blindly such that it does not know which column in
  ## the target matrix should align to which in the loading matrix.
  ## One should perform factor alignment to make sure the two columns are aligned 
  ## in the final correlation matrix
  fa.align <- align_factors(items$a, A_loading, sigma_hat)
  
  A_loading <- fa.align$A_aligned
  sigma_hat <- fa.align$Phi_aligned
  
  ## The pipeline outputs the evaluation results: correlation; bias; RMSE
  return (
    list(
      corr_a_loading = diag(cor(items$a, A_loading)),
      corr_b = as.numeric(cor(items$b, phat$B_hat)),
      bias_a_loading = colMeans((A_loading - items$a)),
      bias_b = mean((items$b - phat$B_hat)),
      bias_sigma = mean((students$sigma_theta - sigma_hat)),
      rmse_a_loading = sqrt(colMeans((A_loading - items$a)^2)),
      rmse_b = sqrt(mean((items$b - phat$B_hat)^2)),
      rmse_sigma = sqrt(mean((students$sigma_theta - sigma_hat)^2))
    )
  )
}

### Pipeline Wrapper


pipeline.func <- function(N, J, K, Within=T, corr=0.1, loading_prop, type='3pl', seed=1234){
  data <- pipeline.dataSim(N, J, K, Within, corr, loading_prop, type, seed)
  set.seed(seed)
  results <- pipeline.model(data, K)
  return (results)
}


# Output simulation data
large_3k_within_lr_even.dat <- pipeline.dataSim(500, 45, 3, T, 0.1, even_prop, "2pl", seed=3456) 

setwd("D:/OneDrive - University of Florida/Projects/2024-2025/CHECKPOINT")
write.csv(as.data.frame(large_3k_within_lr_even.dat$students$theta),"student_theta.csv")
write.csv(as.data.frame(large_3k_within_lr_even.dat$students$sigma_theta),"student_sigma_theta.csv")
write.csv(as.data.frame(large_3k_within_lr_even.dat$items$a),"item_a.csv")
write.csv(as.data.frame(large_3k_within_lr_even.dat$items$b),"item_b.csv")
write.csv(as.data.frame(large_3k_within_lr_even.dat$resp.mat),"resp_mat.csv")

### Single run to check results in R
### To investigate the model returns, you should running each step in the pipeline.
model1 <- pipeline.model(large_3k_within_lr_even.dat, 3)

model1


# Experiments on multiple settings pipeline
even_prop <- c(0.33,0.33,0.34)
large_3k_within_lr_even <- pipeline.func(500, 45, 3, T, 0.1, even_prop, "2pl")
large_3k_between_lr_even <- pipeline.func(500, 45, 3, F, 0.1, even_prop, "2pl")
large_3k_within_hr_even <- pipeline.func(500, 45, 3, T, 0.5, even_prop, "2pl")
large_3k_between_hr_even <- pipeline.func(500, 45, 3, F, 0.5, even_prop, "2pl")
small_3k_within_lr_even <- pipeline.func(200, 45, 3, T, 0.1, even_prop, "2pl")
small_3k_between_lr_even <- pipeline.func(200, 45, 3, F, 0.1, even_prop, "2pl")
small_3k_within_hr_even <- pipeline.func(200, 45, 3, T, 0.5, even_prop, "2pl")
small_3k_between_hr_even <- pipeline.func(200, 45, 3, F, 0.5, even_prop, "2pl")

uneven_prop = c(0.6, 0.25, 0.15)
large_3k_within_lr_uneven <- pipeline.func(500, 45, 3, T, 0.1, uneven_prop, "2pl")
large_3k_between_lr_uneven <- pipeline.func(500, 45, 3, F, 0.1, uneven_prop, "2pl")
large_3k_within_hr_uneven <- pipeline.func(500, 45, 3, T, 0.5, uneven_prop, "2pl")
large_3k_between_hr_uneven <- pipeline.func(500, 45, 3, F, 0.5, uneven_prop, "2pl")
small_3k_within_lr_uneven <- pipeline.func(200, 45, 3, T, 0.1, uneven_prop, "2pl")
small_3k_between_lr_uneven <- pipeline.func(200, 45, 3, F, 0.1, uneven_prop, "2pl")
small_3k_within_hr_uneven <- pipeline.func(200, 45, 3, T, 0.5, uneven_prop, "2pl")
small_3k_between_hr_uneven <- pipeline.func(200, 45, 3, F, 0.5, uneven_prop, "2pl")

large_5k_within_lr_even <- pipeline.func(500, 45, 5, T, 0.1, even_prop, "2pl")
large_5k_between_lr_even <- pipeline.func(500, 45, 5, F, 0.1, even_prop, "2pl")
large_5k_within_hr_even <- pipeline.func(500, 45, 5, T, 0.5, even_prop, "2pl")
large_5k_between_hr_even <- pipeline.func(500, 45, 5, F, 0.5, even_prop, "2pl")
small_5k_within_lr_even <- pipeline.func(200, 45, 5, T, 0.1, even_prop, "2pl")
small_5k_between_lr_even <- pipeline.func(200, 45, 5, F, 0.1, even_prop, "2pl")
small_5k_within_hr_even <- pipeline.func(200, 45, 5, T, 0.5, even_prop, "2pl")
small_5k_between_hr_even <- pipeline.func(200, 45, 5, F, 0.5, even_prop, "2pl")


df.even3 <- map_dfr(mget(c('large_3k_within_lr_even',
          'large_3k_between_lr_even',
          'large_3k_within_hr_even',
          'large_3k_between_hr_even',
          'small_3k_within_lr_even',
          'small_3k_between_lr_even',
          'small_3k_within_hr_even',
          'small_3k_between_hr_even'
)), as.data.frame, .id = "setup")

df.even3 <- df.even3 %>%
  group_by(setup) %>%
  mutate(dims = row_number())

df.uneven3 <- map_dfr(mget(c('large_3k_within_lr_uneven',
                            'large_3k_between_lr_uneven',
                            'large_3k_within_hr_uneven',
                            'large_3k_between_hr_uneven',
                            'small_3k_within_lr_uneven',
                            'small_3k_between_lr_uneven',
                            'small_3k_within_hr_uneven',
                            'small_3k_between_hr_uneven'
)), as.data.frame, .id = "setup")

df.uneven3 <- df.uneven3 %>%
  group_by(setup) %>%
  mutate(dims = row_number())

df.even5 <- map_dfr(mget(c('large_5k_within_lr_even',
                           'large_5k_between_lr_even',
                           'large_5k_within_hr_even',
                           'large_5k_between_hr_even',
                           'small_5k_within_lr_even',
                           'small_5k_between_lr_even',
                           'small_5k_within_hr_even',
                           'small_5k_between_hr_even'
)), as.data.frame, .id = "setup")

df.even5 <- df.even5 %>%
  group_by(setup) %>%
  mutate(dims = row_number())

### Visualize simulation results

ggplot(df.even3 , aes(x = dims, y=corr_a_loading))+
  geom_line() +
  facet_wrap(~setup, nrow=4, ncol=2)+
  scale_x_continuous(breaks = c(1, 2, 3)) +
  labs(y = "Correlation of A loading", x = "Latent factor",
       title = "3 latent dimension setup", subtitle = "with even within-item loading distribution")

ggplot(df.uneven3 , aes(x = dims, y=corr_a_loading))+
  geom_line() +
  facet_wrap(~setup, nrow=4, ncol=2)+
  scale_x_continuous(breaks = c(1, 2, 3)) +
  labs(y = "Correlation of A loading", x = "Latent factor",
       title = "3 latent dimension setup", subtitle = "with uneven within-item loading distribution")

ggplot(df.even3, aes(x = dims, y=rmse_a_loading))+
  geom_line() +
  facet_wrap(~setup, nrow=4, ncol=2)+
  scale_x_continuous(breaks = c(1, 2, 3)) +
  labs(y = "RMSE of A loading", x = "Latent factor")

ggplot(df.even3, aes(x=setup, y=rmse_b))+
  geom_point() +
  labs(y = "RMSE of B")

ggplot(df.even3, aes(x=setup, y=rmse_sigma))+
  geom_point() +
  labs(y = "RMSE of Sigma")

