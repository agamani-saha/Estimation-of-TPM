###########################################################################################

library(MCMCprecision)
library(markovchain)
set.seed(1)
d <- 41

##########################################################################################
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
  
  for (i in 1:(2*N + 1)) q[i] <- (a[i + 1] - a[i] + m[i]*lambda[i] - m[i + 1]*
                                    lambda[i + 1])/(lambda[i]- lambda[i + 1])
  q[2*N + 2] <- Inf
  q <- c(0, q)
  
  ### integrating constants
  Cgki <- rep(0, 2*N + 2)
  Cgki[N + 1] <- exp(a[N+1])*(q[N + 2] - q[N + 1])
  
  for (i in setdiff(1:(2*N + 2), N + 1)) Cgki[i] <- 
    exp(a[i] - m[i]*lambda[i])*(exp(q[i+1]*lambda[i]) - exp(q[i]*lambda[i]))/
    lambda[i]
  # Cgki[!is.finite(Cgki)] <- 1
  Cgk <- sum(Cgki, na.rm = T)
  
  if(!is.finite(Cgk) || Cgk <= 0){
    prob1 <- rep(1/(2*N+2), 2*N+2)
  } else {
    prob1 <- Cgki/Cgk
  }
  
  prob1[!is.finite(prob1)] <- 0
  
  if(sum(prob1) <= 0){
    prob1 <- rep(1/(2*N+2), 2*N+2)
  } else {
    prob1 <- prob1/sum(prob1)
  }

  ii <- sample(1:(2*N+2), size = 1, prob = prob1)
  ### now sample from gki
  if (ii == N + 1){
    sim <- runif(1, q[ii], q[ii + 1])
  } else {
    u <- runif(1)
    sim <- log(u*exp(lambda[ii]*q[ii + 1]) + (1 - u)*exp(lambda[ii]*q[ii]))/lambda[ii]
  }
  
  gkTildeSim <- NA
  
  for (i in 1:(2*N + 2))
    if (q[i] <= sim && sim < q[i + 1])
      gkTildeSim <- exp(a[i] + (sim - m[i])*lambda[i])
  
  return(list(sim = sim, gkTildeSim = gkTildeSim))
}

##### samples from fkTilde using the cover function and rejection sampling method
RejectionSampling <- function(N, J, A, B){
  retVal <- NA
  while (is.na(retVal)){
    ss <- SamplingFromCoverFunction(N, J, A, B)
    gkTildeSim <- ss$gkTildeSim 
    if(!is.finite(gkTildeSim))
      next
    u <- runif(1)
    num <- fkTilde(ss$sim, J, A, B)
    den <- gkTildeSim
    ratio = num/den
    if(is.finite(ratio) && u <= ratio) {retVal <- ss$sim}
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
    # if(B_try > 0){B <- B_try}
    # else{
    #   if(is.na(B) == T){B <- 1e-10}
    # }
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

################################################################################
# Sample TPM 
################################################################################
library(openxlsx)

MC <- 100

sample.size <- 10^5

Burn.in <- 1000
M <- 2000

################################################################################
# STORAGE
################################################################################

RMSE_MLE_vec  <- numeric(MC)
RMSE_GSBP_vec <- numeric(MC)

MAE_MLE_vec  <- numeric(MC)
MAE_GSBP_vec <- numeric(MC)

results <- data.frame()

################################################################################
# MONTE CARLO LOOP
################################################################################
Coverage_GSBP_vec <- numeric(MC)

AvgWidth_GSBP_vec <- numeric(MC)

Time_GSBP_vec <- numeric(MC)
# Store coverage indicator for every cell
Coverage_Cell <- array(
  0,
  dim = c(MC, d, d)
)
# Store lower and upper limits for every cell
Lower_Cell <- array(
  0,
  dim = c(MC,d,d)
)

Upper_Cell <- array(
  0,
  dim = c(MC,d,d)
)
for(mc in 1:MC){
  
  cat("\nReplication =", mc,"\n")
  
  ##########################################################################
  # SIMULATE DATA
  ##########################################################################
  
  random.start <- 0
  
  sim.data <- rep(NA, sample.size)
  
  sim.data[1] <- random.start
  
  for(i in 2:sample.size){
    sim.data[i] <- rgeom(
      n = 1,
      prob = 1/(log(sim.data[i-1] + 10))
    )
  }
  
  ##########################################################################
  # TRANSITION MATRIX
  ##########################################################################
  
  trans.matrix <- function(X, prob = FALSE){
    
    tt <- table(
      c(X[-length(X)]),
      c(X[-1])
    )
    
    if(prob)
      tt <- tt/rowSums(tt)
    
    tt
  }
  
  trans.matrix.sample <- trans.matrix(sim.data)
  
  fullmat_dim <- d
  
  fullnames <- as.character(0:(fullmat_dim-1))
  
  fullmat <- matrix(
    0,
    nrow = fullmat_dim,
    ncol = fullmat_dim,
    dimnames = list(fullnames, fullnames)
  )
  
  fullmat[
    rownames(trans.matrix.sample),
    colnames(trans.matrix.sample)
  ] <- trans.matrix.sample
  
  trans.matrix.sample <- fullmat
  
  sample.prob.matrix <-
    trans.matrix.sample/rowSums(trans.matrix.sample)
  
  sample.prob.matrix[
    is.nan(sample.prob.matrix)
  ] <- 0
  
  ##########################################################################
  # PARAMETERS
  ##########################################################################
  
  n <- trans.matrix.sample
  
  alpha <- 2
  beta <- 2
  b0 <- 1
  N <- 2
  
  ##########################################################################
  # GSBP
  ##########################################################################
  
  bg <- blocked_gibbs(
    N = N,
    n = n,
    Burn.in = Burn.in,
    M = M,
    d = d,
    alpha = alpha,
    beta = beta,
    b0 = b0
  )
  Time_GSBP <-
    sum(
      as.numeric(
        sapply(
          bg,
          function(x) x$time
        )
      )
    )
  
  Time_GSBP_vec[mc] <- Time_GSBP
  Pi_sum <- matrix(0, nrow = d, ncol = d)
  
  Pi_samples <- array(
    0,
    dim = c(M, d, d)
  )
  
  for(i in 1:M){
    
    Pi_sum <- Pi_sum + bg[[i]]$Pi
    
    Pi_samples[i,,] <- bg[[i]]$Pi
    
  }
  Pi_samples[Pi_samples <= 1e-10] <- 0   #since 0 replaced by 1e-10 earlier
  Pi_mean <- Pi_sum/M
  
  # 95% credible intervals
  Lower <- apply(
    Pi_samples,
    c(2,3),
    quantile,
    probs = 0.025
  )
  
  Upper <- apply(
    Pi_samples,
    c(2,3),
    quantile,
    probs = 0.975
  )
  Lower_Cell[mc,,] <- Lower
  
  Upper_Cell[mc,,] <- Upper
  ##################################################
  # Average credible interval width
  ##################################################
  
  AvgWidth_GSBP <-
    mean(Upper - Lower)
  
  AvgWidth_GSBP_vec[mc] <-
    AvgWidth_GSBP
  ##########################################################################
  # TRUE TPM
  ##########################################################################
  
  trans.matrix.true <- matrix(
    NA,
    nrow = d,
    ncol = d
  )
  
  for(i in 0:(d-1)){
    
    p <- 1/log(i+10)
    
    for(j in 0:(d-1)){
      
      trans.matrix.true[i+1,j+1] <-
        ((1-p)^j)*p
      
    }
    
  }
  # ind <- trans.matrix.true > 1e-6
  
  # 
  # Coverage_GSBP <-
  #   mean(
  #     (trans.matrix.true[ind] >= Lower[ind]) &
  #       (trans.matrix.true[ind] <= Upper[ind])
  #   )
  
  Lower_adj <- ifelse(Lower <= 1e-6, 0, Lower)
  
  Coverage_GSBP <- mean(
    (trans.matrix.true >= Lower_adj) &
      (trans.matrix.true <= Upper)
  )
  
  Coverage_GSBP_vec[mc] <- Coverage_GSBP
  ##################################################
  # Cell-wise coverage for this replication
  ##################################################
  
  Coverage_Cell[mc,,] <-
    ifelse(
      trans.matrix.true >= Lower_adj &
        trans.matrix.true <= Upper,
      1,
      0
    )
  ##########################################################################
  # ERRORS
  ##########################################################################
  
  TrueVsMLE <-
    trans.matrix.true -
    sample.prob.matrix
  
  TrueVsEst <-
    trans.matrix.true -
    Pi_mean
  
  ##########################################################################
  # MAE
  ##########################################################################
  
  MAE_MLE <-
    mean(abs(TrueVsMLE))*100
  
  MAE_GSBP <-
    mean(abs(TrueVsEst))*100
  
  ##########################################################################
  # RMSE
  ##########################################################################
  
  RMSE_MLE <-
    sqrt(mean(TrueVsMLE^2))*100
  
  RMSE_GSBP <-
    sqrt(mean(TrueVsEst^2))*100
  
  ##########################################################################
  # STORE
  ##########################################################################
  
  MAE_MLE_vec[mc] <- MAE_MLE
  MAE_GSBP_vec[mc] <- MAE_GSBP
  
  RMSE_MLE_vec[mc] <- RMSE_MLE
  RMSE_GSBP_vec[mc] <- RMSE_GSBP
  
  results <- rbind(
    results,
    data.frame(
      Replication = mc,
      MAE_MLE = MAE_MLE,
      MAE_GSBP = MAE_GSBP,
      RMSE_MLE = RMSE_MLE,
      RMSE_GSBP = RMSE_GSBP,
      Coverage_GSBP = Coverage_GSBP,
      AvgWidth_GSBP = AvgWidth_GSBP,
      Time_GSBP = Time_GSBP
    )
  )
  
}
##################################################
# Coverage probability for each TPM cell
##################################################
Coverage_Matrix <- apply(
  Coverage_Cell,
  c(2,3),
  mean
)

##################################################
# Average lower and upper limits
##################################################

Lower_Matrix <- apply(
  Lower_Cell,
  c(2,3),
  mean
)

Upper_Matrix <- apply(
  Upper_Cell,
  c(2,3),
  mean
)
################################################################################
# SUMMARY
################################################################################

summary.results <- data.frame(
  
  Method = c(
    "MLE",
    "GSBP"
  ),
  
  Mean_MAE = c(
    mean(MAE_MLE_vec),
    mean(MAE_GSBP_vec)
  ),
  
  SD_MAE = c(
    sd(MAE_MLE_vec),
    sd(MAE_GSBP_vec)
  ),
  
  Mean_RMSE = c(
    mean(RMSE_MLE_vec),
    mean(RMSE_GSBP_vec)
  ),
  
  SD_RMSE = c(
    sd(RMSE_MLE_vec),
    sd(RMSE_GSBP_vec)
  ),
  Mean_Coverage = c(
    NA,
    mean(Coverage_GSBP_vec)
  ),
  
  SD_Coverage = c(
    NA,
    sd(Coverage_GSBP_vec)
  ),
  
  Mean_Width = c(
    NA,
    mean(AvgWidth_GSBP_vec)
  ),
  
  SD_Width = c(
    NA,
    sd(AvgWidth_GSBP_vec)
  ),
  
  Runtime = c(
    NA,
    sum(Time_GSBP_vec)
  )
  
)

cat(
  "\nAverage 95% Coverage = ",
  round(mean(Coverage_GSBP_vec)*100,2),
  "%\n"
)

cat(
  "\nCoverage SD = ",
  round(sd(Coverage_GSBP_vec)*100,2),
  "%\n"
)

################################################################################
# EXCEL
################################################################################

wb <- createWorkbook()

addWorksheet(
  wb,
  "Replication_Results"
)

writeData(
  wb,
  "Replication_Results",
  results
)

addWorksheet(
  wb,
  "Summary"
)

writeData(
  wb,
  "Summary",
  summary.results
)
addWorksheet(
  wb,
  "Coverage_Matrix"
)

writeData(
  wb,
  "Coverage_Matrix",
  Coverage_Matrix
)

##################################################
# Lower
##################################################

addWorksheet(
  wb,
  "Lower_Matrix"
)

writeData(
  wb,
  "Lower_Matrix",
  Lower_Matrix
)

##################################################
# Upper
##################################################

addWorksheet(
  wb,
  "Upper_Matrix"
)

writeData(
  wb,
  "Upper_Matrix",
  Upper_Matrix
)

saveWorkbook(
  wb,
  "coverageGeom.xlsx",
  overwrite = TRUE
)

################################################################################
print(results)

print(summary.results)
################################################################################
Coverage_per_Width <-
  mean(Coverage_GSBP_vec) /
  mean(AvgWidth_GSBP_vec)

######################### HEATMAP ###############################################
library(reshape2)
library(ggplot2)

Coverage_df <- melt(Coverage_Matrix)

colnames(Coverage_df) <-
  c(
    "FromState",
    "ToState",
    "Coverage"
  )

ggplot(
  Coverage_df,
  aes(
    x = ToState,
    y = FromState,
    fill = Coverage
  )
) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c(
      "red",
      "orange",
      "yellow",
      "lightgreen",
      "darkgreen"
    ),
    limits = c(0.5,1)
  ) +
  labs(
    title = "95% Credible Interval Coverage",
    x = "To State",
    y = "From State"
  ) +
  theme_minimal()

ggsave(
  filename = "Coverage_Heatmap_10power5_geom.pdf",
  plot = last_plot(),
  width = 8,
  height = 6,
  units = "in"
)