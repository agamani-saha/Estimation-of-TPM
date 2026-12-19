###################################### LOAD LIBRARIES ##############################################
library(quantmod)
library(ggplot2)
set.seed(1)
alpha = 2
beta = 20
b0 = 1
N = 2
Burn.in = 1000
M = 1000

###################################### GET DATASET ##############################################
npages <- 58

Count_train <- read.csv(
  "BMS_WebView2_Train_Count_Top100_Transition.csv",
  check.names = FALSE
)

Count_test <- read.csv(
  "BMS_WebView2_Test_Count_Top100_Transition.csv",
  check.names = FALSE
)

TPM_count_train <- as.matrix(
  Count_train[1:npages, 1:npages]
)

TPM_count_test <- as.matrix(
  Count_test[1:npages, 1:npages]
)

# Remove pages 24 and 55 from BOTH rows and columns
remove <- c(25, 56)

TPM_count_train <- TPM_count_train[
  -remove, -remove, drop = FALSE
]

TPM_count_test <- TPM_count_test[
  -remove, -remove, drop = FALSE
]

# # Remove rows that are all zero in either matrix
# remove <- rowSums(TPM_count_train) == 0 |
#   rowSums(TPM_count_test) == 0
# 
# # Remove the same rows AND columns from both
# TPM_count_train <- TPM_count_train[!remove, !remove, drop = FALSE]
# TPM_count_test  <- TPM_count_test[!remove, !remove, drop = FALSE]

TPM_train <- TPM_count_train/rowSums(TPM_count_train)
TPM_test <- TPM_count_test/rowSums(TPM_count_test)
dimnames(TPM_test) <- NULL
dimnames(TPM_train) <- NULL
dimnames(TPM_count_train) <- NULL
###################################### OUTPUT TPM ##############################################
cat("\n--- Full Dataset TPM ---\n")
print(TPM_test)

cat("\n--- Training Dataset TPM ---\n")
print(TPM_train)

# ###################################### PLOT VOLUME GRAPH ##############################################
# ggplot() +
#   geom_line(data = full_data, aes(x = Date, y = Volume), color = "brown") +
#   geom_line(data = train_data, aes(x = Date, y = Volume), color = "blue") +
#   labs(title = "USO Volume Data: Training (Blue) and Test (Brown)",
#        x = "Date", y = "Volume") +
#   theme_minimal()
##################################### FIT ON TRAINING ########################################################
library(MCMCprecision)
library(markovchain)

d = nrow(TPM_test)

############################# Sampling from Cover Function ###############################################################

fkTilde <- function(x, J, A, B) x^(A - 1)*exp(-B*x)/(gamma(x))^J

SamplingFromCoverFunction <- function(N, J, A, B){
  ###initialize (2N+2) length vector of knots
  m <- rep(0, 2*N + 2)
  
  ### initialize (2N+2) length vectors of intercepts and slopes of the tangent lines
  a <- rep(0, 2*N + 2)
  lambda <- rep(0, 2*N + 2)
  
  ### initialize (2N+2) length vector of points of intersection between the tangent lines
  ### concatenate a 0 in front later on to make q[0] = 0
  q <- rep(0, 2*N + 2)
  
  ### log of the k-th density function
  hkTilde <- function(x) {
    retVal <- -J*log(gamma(x)) + (A - 1)*log(x) - B*x
    return(retVal)
  }
  
  ### and its derivative
  hkPrimeTilde <- function(x) {
    retVal <- -J*psigamma(x, deriv = 0) + (A - 1)/x - B
    return(retVal)
  }
  
  ### central knot
  M <- 1.5*(B > 0) + exp(1 - B/J)*(B < 0)
  m[N + 1] <- optimise(hkTilde, interval = c(0, M), maximum = TRUE, tol = 0.000001)$maximum
  
  ### last knot 
  m[2*N + 2] <- (m[N + 1] + 1.5)*(B > 0) + exp(1 - B/J)*(B < 0)
  
  ### first knot
  m[1] <- 0.5*m[N + 1]
  
  ### last-but-one knot
  m[2*N + 1] <- mean(c(m[N + 1], m[2*N + 2]))
  
  ### rest of the notes filled up in an equi-spaced manner
  if (N > 1){
    m[2:N] <- seq(m[1], m[N + 1], length.out = N + 1)[-c(1, N + 1)]
    m[(N + 2):(2*N)] <- seq(m[N + 1], m[2*N + 1], length.out = N + 1)[-c(1, N + 1)]
  }
  
  for (i in 1:(2*N + 2)) {
    a[i] <- hkTilde(m[i])
    lambda[i] <- hkPrimeTilde(m[i])
  }
  
  for (i in 1:(2*N + 1)) q[i] <- (a[i + 1] - a[i] + m[i]*lambda[i] - m[i + 1]*lambda[i + 1])/(lambda[i]- lambda[i + 1])
  q[2*N + 2] <- Inf
  q <- c(0, q)
  
  ### integrating constants
  Cgki <- rep(0, 2*N + 2)
  Cgki[N + 1] <- exp(a[N+1])*(q[N + 2] - q[N + 1])
  
  for (i in setdiff(1:(2*N + 2), N + 1)) Cgki[i] <- exp(a[i] - m[i]*lambda[i])*(exp(q[i+1]*lambda[i]) - exp(q[i]*lambda[i]))/lambda[i]
  Cgk <- sum(Cgki)
  
  
  ii <- sample(1:(2*N+2), size = 1, prob = Cgki/Cgk)
  ### now sample from gki
  if (ii == N + 1){
    sim <- runif(1, q[ii], q[ii + 1])
  } else {
    u <- runif(1)
    sim <- log(u*exp(lambda[ii]*q[ii + 1]) + (1 - u)*exp(lambda[ii]*q[ii]))/lambda[ii]
  }
  
  for (i in 1:(2*N + 2)) if (q[i] <= sim && sim < q[i + 1]) gkTildeSim <- exp(a[i] + (sim - m[i])*lambda[i])
  
  return(list(sim = sim, gkTildeSim = gkTildeSim))
}

##### samples from fkTilde using the cover function and rejection sampling method
RejectionSampling <- function(N, J, A, B){
  retVal <- NA
  while (is.na(retVal)){
    ss <- SamplingFromCoverFunction(N, J, A, B)
    gkTildeSim <- ss$gkTildeSim 
    u <- runif(1)
    if (u <= fkTilde(ss$sim, J, A, B)/gkTildeSim) retVal <- ss$sim
  }
  return(retVal)
}

#################### BLOCKED GIBBS SAMPLER #####################################
# Function to draw samples from a dirichlet distribution.
# alpha : concentration parameters

update_Pi = function(n, t){
  
  Pi =  matrix(NA, nrow = d, ncol = d)
  
  for(i in 1:d){
    
    # n_j = (n_j1, ..., n_jL), n_jk = \sum_i I(Z_ji = k)
    n_i = n[i, ]
    
    # Pi |... follows Dirichlet (n_j + t)
    Pi.draw = rdirichlet(1, n_i + t)
    
    # setting an lower bound of 10^(-10) for \pi_jk's to avoid numerical issues
    Pi.ind = which(Pi.draw < 1e-10)
    
    if(length(Pi.ind) > 0){
      
      Pi.draw[Pi.ind] = 1e-10
      
      excess.P = sum(Pi.draw) - 1
      
      ind.max = which.max(Pi.draw)
      Pi.draw[ind.max] = Pi.draw[ind.max] - excess.P
    }
    
    Pi[i, ] = Pi.draw
  }
  return(Pi)
}

update_u = function(d, sum_t){
  u = rgamma(d, shape = sum_t, scale = 1)
  return(u)
}

update_w = function(d, alpha, t){
  w = rep(NA, d)
  for(j in 1:d){
    sum_t_j = sum(t[j:(length(t))])
    w[j] = rgamma(1, shape = alpha, scale = sum_t_j)
  }
  return(w)
}

update_Beta = function(n, N, Pi, alpha, beta, B, u, w){
  
  d <- ncol(n)
  delta <- c(rep(alpha, d - 1), beta)
  
  log_u = sum(log(u))
  log.p = colSums(log(Pi))
  
  # log.p tends to -\infty for unoccupied clusters
  # setting a threshold of -10^10 for log.p to avoid numerical issues
  log.p = sapply(1:d, function(x) ifelse(var(Pi[,x]) == 0, -1e+10, log.p))
  
  # draw t_j from f_j(.), j = 1, 2,..., d.
  t = rep(NA, d)
  for(i in 1:d){
    A = delta[i]
    sum_w = sum(w[1:i])
    B = b0 + sum_w - log.p[i] - log_u
    t[i] = RejectionSampling(N = N, J = d, A = A, B = B)
  }
  sum_t = sum(t)
  Beta = t/sum_t
  
  return(list("Beta" = Beta, "sum_t" = sum_t, "t" = t))
}

blocked_gibbs = function(N, n, Burn.in, M, d, alpha, beta, b0){
  
  # set initial values for running the Gibbs sampler
  Pi = matrix(1/d, nrow = d, ncol = d)
  
  t = rep(1/d, d)
  u = rgamma(n = d, shape = 1, rate = 1)
  w = rgamma(n = d, shape = 1, rate = 1)
  
  # list to store the posterior samples
  Iterates = vector(mode = "list", length = M)
  
  for(m in 1:(M + Burn.in)){
    
    # time at the beginning
    T1 = Sys.time()
    
    # update Pi
    Pi = update_Pi(n = n, t = t)
    
    # update t and Beta 
    res = update_Beta(n = n, N = N, Pi = Pi, alpha = alpha, beta = beta, 
                      B = B, u = u, w = w)
    Beta = res$Beta
    sum_t = res$sum_t
    t = res$t
    
    # update u
    u = update_u(sum_t = sum_t, d = d)
    
    # update w
    w = update_w(d = d, alpha = alpha, t = t)
    
    # time at the end of all updates
    T2 = Sys.time()
    Tdiff =  difftime(T2, T1, units = "secs")
    
    
    # print every 200th iteration
    if(m %% 200 == 0){
      print(paste("iteration :", m))
    }
    
    # store samples after Burn in
    if(m > Burn.in){
      Iterates[[m-Burn.in]] = list("Pi" = Pi, "Beta" = Beta, 
                                   "t" = t, "w" = w,
                                   "u" = u, "time" = Tdiff)
    }
  }
  return(Iterates)
  
}


########################## Calculate MLE and GSBP #########################
n <- matrix(rep(0, d*d), nrow = d)
dim_sample <- nrow(TPM_count_train)
n[1:dim_sample, 1:dim_sample] <- as.matrix(TPM_count_train)[1:d,1:d]

bg <- blocked_gibbs(N = N, n = n, Burn.in = Burn.in, M = M, d = d, alpha = alpha, 
                    beta = beta, b0 = b0)

################################# calculate posterior mean #############################################
Pi_sum =  matrix(rep(0, d*d), nrow = d)
Pi_error = rep(0, d)
for(i in 1:M){
  Pi_sum = Pi_sum + bg[[i]]$Pi
  #Pi_error[i] = sqrt(mean((bg[[i]]$Pi - TPM_test)^2))
}
Pi_mean = Pi_sum/M
######################################################################################################
TPM_count_train_Extended = n/rowSums(n)
TPM_count_train_Extended[is.nan(TPM_count_train_Extended)] <- 0

############################## Empirical Bayes #######################################################
empirical_bayes_markov <- function(Y, tol = 1e-6, max_iter = 100) {
  # Y: k x k matrix of transition proportions (y_ij = n_ij / n_i.)
  
  k <- ncol(Y)
  
  # ---- Step 1: Compute geometric means G_j ----
  G <- apply(Y, 2, function(col) {
    exp(mean(log(col)))
  })
  
  # ---- Step 2: Initial alpha estimates ----
  sumG <- sum(G)
  
  alpha_dot <- ((k - 1) / 2) / (1 - sumG) + 1/2
  
  alpha_vec <- 1/2 + (alpha_dot - 1/2) * G
  
  # ---- Step 3: Newton-Raphson Iteration ----
  
  for (iter in 1:max_iter) {
    
    alpha_old <- alpha_vec
    alpha_dot <- sum(alpha_vec)
    
    # ---- Score vector ----
    S <- numeric(k)
    for (j in 1:k) {
      S[j] <- k * digamma(alpha_dot) - k * digamma(alpha_vec[j]) + sum(log(Y[, j]))
    }
    
    # ---- Information matrix ----
    trig_alpha <- trigamma(alpha_vec)
    trig_sum <- trigamma(alpha_dot)
    
    D <- diag(trig_alpha)
    I <- k * (D - trig_sum * matrix(1, k, k))
    
    # ---- Update step ----
    delta <- delta <- MASS::ginv(I) %*% S
    alpha_vec <- alpha_vec + delta
    
    # ---- Convergence check ----
    if (max(abs(alpha_vec - alpha_old)) < tol) {
      cat("Converged in", iter, "iterations\n")
      break
    }
  }
  
  return(alpha_vec)
}
TPM_train[TPM_train == 0] <- 1e-10
alpha_est <- empirical_bayes_markov(TPM_train)

print(alpha_est)
##
estimate_TPM_EB <- function(n, alpha_est) {
  
  d <- nrow(n)
  alpha_sum <- sum(alpha_est)
  
  P_EB <- matrix(0, d, d)
  
  for (i in 1:d) {
    row_sum <- sum(n[i, ])
    
    if (row_sum == 0) {
      # fallback: use prior
      P_EB[i, ] <- alpha_est / alpha_sum
    } else {
      P_EB[i, ] <- (n[i, ] + alpha_est) / (row_sum + alpha_sum)
    }
  }
  
  return(P_EB)
}
P_EB <- estimate_TPM_EB(TPM_count_train_Extended, alpha_est)

round(P_EB, 3)
############################## Empirical Bayes Hyperparameters different #######################################################
empirical_bayes_markov_unequal <- function(n, tol = 1e-6, max_iter = 100) {
  # n: k x k transition count matrix
  
  k <- nrow(n)
  
  alpha_vec2 <- matrix(1, k, k)  # initial values
  
  for (i in 1:k) {
    
    ni <- n[i, ]
    ni_dot <- sum(ni)
    
    alpha_i <- rep(1, k)
    
    for (iter in 1:max_iter) {
      
      alpha_old <- alpha_i
      alpha_dot <- sum(alpha_i)
      
      # ---- Score vector ----
      S <- numeric(k)
      for (j in 1:k) {
        S[j] <- digamma(alpha_dot) - digamma(alpha_i[j]) +
          digamma(ni[j] + alpha_i[j]) - digamma(ni_dot + alpha_dot)
      }
      
      # ---- Information matrix ----
      trig_alpha <- trigamma(alpha_i)
      trig_nalpha <- trigamma(ni + alpha_i)
      
      trig_sum <- trigamma(alpha_dot)
      trig_nsum <- trigamma(ni_dot + alpha_dot)
      
      d_vec <- trig_alpha - trig_nalpha
      c_val <- trig_sum - trig_nsum
      
      D <- diag(d_vec)
      I <- D - c_val * matrix(1, k, k)
      
      # ---- Update step ----
      delta <- MASS::ginv(I) %*% S
      alpha_i <- alpha_i + as.vector(delta)
      
      # ---- Stability ----
      alpha_i[alpha_i <= 1e-10] <- 1e-10
      
      # ---- Convergence ----
      if (max(abs(alpha_i - alpha_old)) < tol) {
        cat("Row", i, "converged in", iter, "iterations\n")
        break
      }
    }
    
    alpha_vec2[i, ] <- alpha_i
  }
  
  return(alpha_vec2)
}
alpha_vec2 <- empirical_bayes_markov_unequal(as.matrix(TPM_count_train))

print(alpha_vec2)
estimate_TPM_EB_unequal <- function(n, alpha_vec2) {
  
  d <- nrow(n)
  P_EB2 <- matrix(0, d, d)
  
  for (i in 1:d) {
    
    row_sum <- sum(n[i, ])
    alpha_sum <- sum(alpha_vec2[i, ])
    
    if (row_sum == 0) {
      P_EB2[i, ] <- alpha_vec2[i, ] / alpha_sum
    } else {
      P_EB2[i, ] <- (n[i, ] + alpha_vec2[i, ]) / (row_sum + alpha_sum)
    }
  }
  
  return(P_EB2)
}
P_EB2 <- estimate_TPM_EB_unequal(as.matrix(TPM_count_train), alpha_vec2)

round(P_EB2, 3)

################################################################################
TrueVsMLE = as.matrix(TPM_test - TPM_count_train_Extended)
SampVsEst = as.matrix(TPM_count_train_Extended - Pi_mean)
TrueVsEst = as.matrix(TPM_test - Pi_mean)
TrueVsPB = as.matrix(TPM_test - P_EB)
TrueVsPB2 = as.matrix(TPM_test - P_EB2)

#round(trans.matrix.true,3)
round(Pi_mean,3)
round(mean(abs(TrueVsMLE), na.rm = T)*100, 4)
round(mean(abs(TrueVsEst), na.rm = T)*100, 4)
round(mean(abs(TrueVsPB), na.rm = T)*100, 4)
round(mean(abs(TrueVsPB2), na.rm = T)*100, 4)
RMSE_MLE <- sqrt(mean(TrueVsMLE^2, na.rm = T)) * 100
RMSE_GSBP <- sqrt(mean(TrueVsEst^2, na.rm = T)) * 100
RMSE_PB <- sqrt(mean(TrueVsPB^2, na.rm = T)) * 100
RMSE_PB2 <- sqrt(mean(TrueVsPB2^2, na.rm = T)) * 100
round(RMSE_MLE, 4)
round(RMSE_GSBP, 4)
round(RMSE_PB, 4)
round(RMSE_PB2, 4)




library(openxlsx)
# Use the original TPM_count_train names
rownames(Pi_mean) <- colnames(TPM_count_test)
colnames(Pi_mean) <- colnames(TPM_count_test)

rownames(TPM_test) <- colnames(TPM_count_test)
colnames(TPM_test) <- colnames(TPM_count_test)

rownames(TPM_train) <- colnames(TPM_count_test)
colnames(TPM_train) <- colnames(TPM_count_test)
# =========================================================
# CREATE DIFFERENCE MATRIX
# =========================================================

Difference <- abs(Pi_mean - TPM_test) -
  abs(TPM_train - TPM_test)


# =========================================================
# CREATE EXCEL WORKBOOK
# =========================================================

wb <- createWorkbook()

# Add sheets
addWorksheet(wb, "Pi_mean")
addWorksheet(wb, "TPM_train")
addWorksheet(wb, "TPM_test")
addWorksheet(wb, "Difference")


# =========================================================
# WRITE MATRICES
# =========================================================

writeData(
  wb,
  "Pi_mean",
  Pi_mean,
  rowNames = TRUE
)

writeData(
  wb,
  "TPM_train",
  TPM_train,
  rowNames = TRUE
)

writeData(
  wb,
  "TPM_test",
  TPM_test,
  rowNames = TRUE
)

writeData(
  wb,
  "Difference",
  Difference,
  rowNames = TRUE
)


# =========================================================
# SAVE EXCEL FILE
# =========================================================

saveWorkbook(
  wb,
  "TPM_comparison.xlsx",
  overwrite = TRUE
)



###################################### GRAPH ###################################

############################################################
# FIGURE 1: STATE-WISE RMSE FOR ALL METHODS
############################################################

library(ggplot2)
library(reshape2)

# ----------------------------------------------------------
# True TPM
# ----------------------------------------------------------
P_true <- as.matrix(TPM_test)

# ----------------------------------------------------------
# Estimated TPMs
# ----------------------------------------------------------
P_MLE  <- as.matrix(TPM_count_train_Extended)
#P_HSBP <- as.matrix(Pi_mean)
P_GHSBP <- as.matrix(Pi_mean)
P_EB   <- as.matrix(P_EB)
P_EB2  <- as.matrix(P_EB2)

############################################################
# TPM ESTIMATION ERROR HEATMAPS
# First 40 states: 0--39
# 3 panels top row + 2 panels bottom row
############################################################

library(ggplot2)

# ----------------------------------------------------------
# Restrict to first 40 states
# ----------------------------------------------------------

P_true_40   <- as.matrix(P_true)[1:40, 1:40]
P_MLE_40    <- as.matrix(P_MLE)[1:40, 1:40]
P_HSBP_40   <- as.matrix(P_HSBP)[1:40, 1:40]
P_GHSBP_40  <- as.matrix(P_GHSBP)[1:40, 1:40]
P_EB_40     <- as.matrix(P_EB)[1:40, 1:40]
P_EB2_40    <- as.matrix(P_EB2)[1:40, 1:40]


# ----------------------------------------------------------
# Error matrices
# ----------------------------------------------------------

Error_MLE_40   <- P_MLE_40   - P_true_40
Error_HSBP_40  <- P_HSBP_40  - P_true_40
Error_GHSBP_40 <- P_GHSBP_40 - P_true_40
Error_EB_40    <- P_EB_40    - P_true_40
Error_EB2_40   <- P_EB2_40   - P_true_40


# ----------------------------------------------------------
# Function to convert matrix to data frame
# ----------------------------------------------------------

matrix_to_df <- function(E, method) {
  
  df <- as.data.frame(as.table(E))
  
  names(df) <- c("From", "To", "Error")
  
  # Original state labels: 0--39
  df$From <- as.numeric(df$From) - 1
  df$To   <- as.numeric(df$To) - 1
  
  df$Method <- method
  
  return(df)
}


# ----------------------------------------------------------
# Combine all five methods
# ----------------------------------------------------------

error_df <- rbind(
  
  matrix_to_df(Error_MLE_40,   "MLE"),
  matrix_to_df(Error_HSBP_40,  "HSBP"),
  matrix_to_df(Error_GHSBP_40, "GHSBP"),
  matrix_to_df(Error_EB_40,    "Bayes (Same)"),
  matrix_to_df(Error_EB2_40,   "Bayes (Diff)")
)


# ----------------------------------------------------------
# Method order
# ----------------------------------------------------------

error_df$Method <- factor(
  error_df$Method,
  levels = c(
    "MLE",
    "HSBP",
    "GHSBP",
    "Bayes (Same)",
    "Bayes (Diff)"
  )
)


# ----------------------------------------------------------
# Absolute estimation error
# ----------------------------------------------------------

error_df$AbsError <- abs(error_df$Error)


# ----------------------------------------------------------
# Common colour scale
# ----------------------------------------------------------

max_error <- max(
  error_df$AbsError,
  na.rm = TRUE
)


# ----------------------------------------------------------
# HEATMAP
# ----------------------------------------------------------

p_error <- ggplot(
  error_df,
  aes(
    x = To,
    y = From,
    fill = AbsError
  )
) +
  
  geom_tile() +
  
  scale_fill_gradient(
    low = "white",
    high = "red",
    limits = c(0, max_error),
    name = "Absolute\nerror"
  ) +
  
  facet_wrap(
    ~Method,
    ncol = 3
  ) +
  
  scale_x_continuous(
    breaks = c(0, 15, 30),
    limits = c(-0.5, 39.5),
    expand = c(0, 0)
  ) +
  
  scale_y_continuous(
    breaks = c(0, 15, 30),
    limits = c(-0.5, 39.5),
    expand = c(0, 0)
  ) +
  
  coord_fixed() +
  
  labs(
    x = "Destination state",
    y = "Origin state"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    
    panel.grid = element_blank(),
    
    strip.background = element_blank(),
    
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.x = element_text(
      size = 8
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    axis.title = element_text(
      size = 12
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 10
    ),
    
    legend.text = element_text(
      size = 9
    ),
    
    panel.spacing = unit(1, "lines")
  )

p_error