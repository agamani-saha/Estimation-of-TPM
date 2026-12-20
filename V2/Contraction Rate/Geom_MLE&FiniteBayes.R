
################################################################################
# TPM CONTRACTION RATE STUDY
# Methods:
#   1. MLE
#   2. Empirical Bayes (Common Hyperparameter)
#   3. Empirical Bayes (Row-Specific Hyperparameters)
#
# Design:
#   - Generate MC long chains of length max(n.grid)
#   - Use prefixes of each chain for different sample sizes
#   - Compute RMSE against the true TPM
#   - Save results to Excel
################################################################################

library(MCMCprecision)
library(markovchain)
library(openxlsx)

set.seed(123)

################################################################################
# SETTINGS
################################################################################

d <- 41

MC <- 20

n.grid <- c(
  100,
  300,
  1000,
  3000,
  10000,
  30000,
  100000,
  300000,
  1000000
)

################################################################################
# HELPER FUNCTIONS
################################################################################

trans.matrix <- function(X, prob = FALSE) {
  
  tt <- table(
    c(X[-length(X)]),
    c(X[-1])
  )
  
  if(prob) {
    tt <- tt / rowSums(tt)
  }
  
  tt
}

generate_chain <- function(sample.size) {
  
  sim.data <- numeric(sample.size)
  
  sim.data[1] <- 0
  
  for(i in 2:sample.size) {
    
    sim.data[i] <- rgeom(
      n = 1,
      prob = 1 / log(sim.data[i - 1] + 10)
    )
  }
  
  sim.data
}

build_count_matrix <- function(chain, d) {
  
  tm <- trans.matrix(chain)
  
  fullnames <- as.character(0:(d - 1))
  
  fullmat <- matrix(
    0,
    nrow = d,
    ncol = d,
    dimnames = list(fullnames, fullnames)
  )
  
  if(length(tm) > 0) {
    
    rn <- intersect(rownames(tm), fullnames)
    cn <- intersect(colnames(tm), fullnames)
    
    fullmat[rn, cn] <- tm[rn, cn]
  }
  
  fullmat
}

build_true_tpm <- function(d) {
  
  P <- matrix(0, d, d)
  
  for(i in 0:(d - 1)) {
    
    p <- 1 / log(i + 10)
    
    for(j in 0:(d - 1)) {
      
      P[i + 1, j + 1] <- ((1 - p)^j) * p
    }
    
    P[i + 1, ] <- P[i + 1, ] / sum(P[i + 1, ])
  }
  
  P
}

rmse_tpm <- function(P.true, P.est) {
  
  sqrt(mean((P.true - P.est)^2)) * 100
}

################################################################################
# EMPIRICAL BAYES (COMMON HYPERPARAMETER)
################################################################################

empirical_bayes_markov <- function(Y,
                                   tol = 1e-6,
                                   max_iter = 100) {
  
  k <- ncol(Y)
  
  G <- apply(
    Y,
    2,
    function(col) exp(mean(log(col)))
  )
  
  sumG <- sum(G)
  
  alpha_dot <- ((k - 1) / 2) / (1 - sumG) + 1/2
  
  alpha_vec <- 1/2 + (alpha_dot - 1/2) * G
  
  for(iter in 1:max_iter) {
    
    alpha_old <- alpha_vec
    
    alpha_dot <- sum(alpha_vec)
    
    S <- numeric(k)
    
    for(j in 1:k) {
      
      S[j] <- k * digamma(alpha_dot) -
        k * digamma(alpha_vec[j]) +
        sum(log(Y[, j]))
    }
    
    trig_alpha <- trigamma(alpha_vec)
    trig_sum   <- trigamma(alpha_dot)
    
    D <- diag(trig_alpha)
    
    I <- k * (
      D -
        trig_sum * matrix(1, k, k)
    )
    
    delta <- MASS::ginv(I) %*% S
    
    while(any(alpha_vec + delta <= 0)){
      delta <- delta / 2
    }
    alpha_vec <- alpha_vec + as.vector(delta)
    
    alpha_vec[alpha_vec < 1e-6] <- 1e-6
    
    if(max(abs(alpha_vec - alpha_old)) < tol) {
      break
    }
  }
  
  alpha_vec
}

estimate_TPM_EB <- function(n, alpha_est) {
  
  d <- nrow(n)
  
  alpha_sum <- sum(alpha_est)
  
  P <- matrix(0, d, d)
  
  for(i in 1:d) {
    
    row_sum <- sum(n[i, ])
    
    if(row_sum == 0) {
      
      P[i, ] <- alpha_est / alpha_sum
      
    } else {
      
      P[i, ] <- (n[i, ] + alpha_est) /
        (row_sum + alpha_sum)
    }
  }
  
  P
}

################################################################################
# EMPIRICAL BAYES (ROW-SPECIFIC HYPERPARAMETERS)
################################################################################

empirical_bayes_markov_unequal <- function(n,
                                           tol = 1e-6,
                                           max_iter = 100) {
  
  k <- nrow(n)
  
  alpha_mat <- matrix(1, k, k)
  
  for(i in 1:k) {
    
    ni <- n[i, ]
    ni_dot <- sum(ni)
    
    alpha_i <- rep(1, k)
    
    for(iter in 1:max_iter) {
      
      alpha_old <- alpha_i
      
      alpha_dot <- sum(alpha_i)
      
      S <- numeric(k)
      
      for(j in 1:k) {
        
        S[j] <- digamma(alpha_dot) -
          digamma(alpha_i[j]) +
          digamma(ni[j] + alpha_i[j]) -
          digamma(ni_dot + alpha_dot)
      }
      
      trig_alpha  <- trigamma(alpha_i)
      trig_nalpha <- trigamma(ni + alpha_i)
      
      trig_sum  <- trigamma(alpha_dot)
      trig_nsum <- trigamma(ni_dot + alpha_dot)
      
      d_vec <- trig_alpha - trig_nalpha
      c_val <- trig_sum - trig_nsum
      
      I <- diag(d_vec) -
        c_val * matrix(1, k, k)
      
      delta <- MASS::ginv(I) %*% S
      
      while(any(alpha_i + as.vector(delta) <= 0)){
        delta <- delta / 2
      }
      alpha_i <- alpha_i + as.vector(delta)
      
      alpha_i[alpha_i < 1e-6] <- 1e-6
      
      
      if(max(abs(alpha_i - alpha_old)) < tol) {
        break
      }
    }
    
    alpha_mat[i, ] <- alpha_i
  }
  
  alpha_mat
}

estimate_TPM_EB_unequal <- function(n,
                                    alpha_mat) {
  
  d <- nrow(n)
  
  P <- matrix(0, d, d)
  
  for(i in 1:d) {
    
    row_sum <- sum(n[i, ])
    
    alpha_sum <- sum(alpha_mat[i, ])
    
    if(row_sum == 0) {
      
      P[i, ] <- alpha_mat[i, ] / alpha_sum
      
    } else {
      
      P[i, ] <- (n[i, ] + alpha_mat[i, ]) /
        (row_sum + alpha_sum)
    }
  }
  
  P
}

################################################################################
# TRUE TPM
################################################################################

P.true <- build_true_tpm(d)

################################################################################
# STORAGE
################################################################################

results <- data.frame()

################################################################################
# MONTE CARLO
################################################################################

for(mc in 1:MC) {
  
  cat("\n")
  cat("====================================================\n")
  cat("Replication:", mc, "\n")
  cat("====================================================\n")
  
  long.chain <- generate_chain(max(n.grid))
  
  for(n.current in n.grid) {
    
    cat("Sample Size:", n.current, "\n")
    
    chain <- long.chain[1:n.current]
    
    count.mat <- build_count_matrix(
      chain = chain,
      d = d
    )
    
    ###########################################################################
    # MLE
    ###########################################################################
    
    P.mle <- count.mat / rowSums(count.mat)
    
    P.mle[is.nan(P.mle)] <- 0
    
    rmse.mle <- rmse_tpm(
      P.true,
      P.mle
    )
    
    ###########################################################################
    # Bayes (Same)
    ###########################################################################
    
    Y <- P.mle
    
    Y[Y == 0] <- 1e-10
    
    alpha_est <- empirical_bayes_markov(Y)
    max_strength <- 20
    
    if(sum(alpha_est) > max_strength){
      alpha_est <- alpha_est / sum(alpha_est) * max_strength
    }
    
    P.pb <- estimate_TPM_EB(
      count.mat,
      alpha_est
    )
    
    rmse.pb <- rmse_tpm(
      P.true,
      P.pb
    )
    
    ###########################################################################
    # Bayes (Diff)
    ###########################################################################
    
    alpha.mat <- empirical_bayes_markov_unequal(
      count.mat
    )
    
    P.pb2 <- estimate_TPM_EB_unequal(
      count.mat,
      alpha.mat
    )
    
    rmse.pb2 <- rmse_tpm(
      P.true,
      P.pb2
    )
    
    ###########################################################################
    # SAVE
    ###########################################################################
    
    results <- rbind(
      results,
      
      data.frame(
        Replication = mc,
        SampleSize = n.current,
        Method = "MLE",
        RMSE = rmse.mle
      ),
      
      data.frame(
        Replication = mc,
        SampleSize = n.current,
        Method = "Bayes (Same)",
        RMSE = rmse.pb
      ),
      
      data.frame(
        Replication = mc,
        SampleSize = n.current,
        Method = "Bayes (Diff)",
        RMSE = rmse.pb2
      )
    )
  }
}

################################################################################
# SUMMARY TABLE
################################################################################

summary.results <- aggregate(
  RMSE ~ SampleSize + Method,
  data = results,
  FUN = function(x) {
    c(
      Mean = mean(x),
      SD = sd(x)
    )
  }
)

summary.results <- do.call(
  data.frame,
  summary.results
)

names(summary.results) <- c(
  "SampleSize",
  "Method",
  "Mean_RMSE",
  "SD_RMSE"
)

################################################################################
# CONTRACTION RATE ESTIMATION
################################################################################

rate.results <- data.frame()

for(m in unique(summary.results$Method)) {
  
  temp <- subset(
    summary.results,
    Method == m
  )
  
  fit <- lm(
    log(Mean_RMSE) ~ log(SampleSize),
    data = temp
  )
  
  slope <- coef(fit)[2]
  
  rate.results <- rbind(
    rate.results,
    
    data.frame(
      Method = m,
      ContractionRate = -slope,
      R2 = summary(fit)$r.squared
    )
  )
}

################################################################################
# EXPORT TO EXCEL
################################################################################

wb <- createWorkbook()

addWorksheet(wb, "Raw_RMSE")
writeData(wb, "Raw_RMSE", results)

addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary.results)

addWorksheet(wb, "Contraction_Rates")
writeData(wb, "Contraction_Rates", rate.results)

saveWorkbook(
  wb,
  "TPM_Contraction_Study.xlsx",
  overwrite = TRUE
)

################################################################################
# PRINT RESULTS
################################################################################

cat("\n")
cat("====================================================\n")
cat("SUMMARY RESULTS\n")
cat("====================================================\n")
print(summary.results)

cat("\n")
cat("====================================================\n")
cat("CONTRACTION RATES\n")
cat("====================================================\n")
print(rate.results)


library(ggplot2)

ggplot(summary.results,
       aes(x = SampleSize,
           y = Mean_RMSE,
           colour = Method)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    x = "Sample size (log scale)",
    y = "RMSE (%) (log scale)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )
