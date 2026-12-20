
library(openxlsx)

###############################################################################
# SETTINGS
###############################################################################

MC <- 20

sample.vec <- c(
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

d <- 40

###############################################################################
# TRUE TPM
###############################################################################

P.true <- matrix(0, d, d)

for(i in 0:(d-1)){
  
  p <- 1/log(i + 10)
  
  for(j in 0:(d-1)){
    
    P.true[i+1,j+1] <- p*(1-p)^j
  }
  
  P.true[i+1,] <- P.true[i+1,]/sum(P.true[i+1,])
}

###############################################################################
# STORAGE
###############################################################################

results <- data.frame()

###############################################################################
# MONTE CARLO LOOP
###############################################################################

for(mc in 1:MC){
  
  cat("Replication:", mc, "\n")
  
  ###########################################################################
  # ONE LONG CHAIN
  ###########################################################################
  
  Nmax <- max(sample.vec)
  
  sim.data <- numeric(Nmax)
  
  sim.data[1] <- 0
  
  for(t in 2:Nmax){
    
    sim.data[t] <- rgeom(
      1,
      prob = 1/log(sim.data[t-1] + 10)
    )
  }
  
  ###########################################################################
  # SAMPLE SIZE LOOP
  ###########################################################################
  
  for(n.current in sample.vec){
    
    cat("n =", n.current, "\n")
    
    chain <- sim.data[1:n.current]
    
    #########################################################################
    # BUILD COUNT MATRIX
    #########################################################################
    
    trans.matrix <- table(
      chain[-length(chain)],
      chain[-1]
    )
    
    fullmat <- matrix(
      0,
      nrow = d,
      ncol = d
    )
    
    rr <- min(d, nrow(trans.matrix))
    cc <- min(d, ncol(trans.matrix))
    
    fullmat[1:rr,1:cc] <-
      trans.matrix[1:rr,1:cc]
    
    #########################################################################
    # HSBP
    #########################################################################
    
    ## INSERT YOUR HSBP CODE HERE
    
    HSBP.mean <- Pi_mean_HSBP
    
    rmse.hsbp <-
      sqrt(
        mean(
          (P.true - HSBP.mean)^2
        )
      )*100
    
    #########################################################################
    # GHSBP
    #########################################################################
    
    ## INSERT YOUR GHSBP CODE HERE
    
    GHSBP.mean <- Pi_mean_GHSBP
    
    rmse.ghsbp <-
      sqrt(
        mean(
          (P.true - GHSBP.mean)^2
        )
      )*100
    
    #########################################################################
    # SAVE
    #########################################################################
    
    results <- rbind(
      results,
      
      data.frame(
        Replication = mc,
        SampleSize = n.current,
        Method = "HSBP",
        RMSE = rmse.hsbp
      ),
      
      data.frame(
        Replication = mc,
        SampleSize = n.current,
        Method = "GHSBP",
        RMSE = rmse.ghsbp
      )
    )
  }
}

###############################################################################
# SUMMARY
###############################################################################

summary.results <- aggregate(
  RMSE ~ SampleSize + Method,
  data = results,
  FUN = function(x){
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

names(summary.results) <-
  c(
    "SampleSize",
    "Method",
    "Mean_RMSE",
    "SD_RMSE"
  )

###############################################################################
# CONTRACTION RATES
###############################################################################

rate.results <- data.frame()

for(m in unique(summary.results$Method)){
  
  temp <- subset(
    summary.results,
    Method == m
  )
  
  fit <- lm(
    log(Mean_RMSE) ~ log(SampleSize),
    data = temp
  )
  
  rate.results <- rbind(
    rate.results,
    
    data.frame(
      Method = m,
      ContractionRate = -coef(fit)[2],
      R2 = summary(fit)$r.squared
    )
  )
}

###############################################################################
# EXPORT
###############################################################################

wb <- createWorkbook()

addWorksheet(wb, "Raw_RMSE")
writeData(wb, "Raw_RMSE", results)

addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary.results)

addWorksheet(wb, "Contraction_Rates")
writeData(wb, "Contraction_Rates", rate.results)

saveWorkbook(
  wb,
  "HSBP_GHSBP_Contraction.xlsx",
  overwrite = TRUE
)

print(summary.results)
print(rate.results)