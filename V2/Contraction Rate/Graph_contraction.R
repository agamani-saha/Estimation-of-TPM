###############################################################################
# Contraction Rate Analysis
# Fits: log(RMSE) = c - alpha * log(n)
# Saves publication-quality PDF for Overleaf
###############################################################################

library(ggplot2)
library(dplyr)

###############################################################################
# DATA
###############################################################################

df <- readxl::read_xlsx("TPM_Contraction_Study.xlsx", sheet = "Summary")
###############################################################################
# CONTRACTION RATES
###############################################################################

rates <- df %>%
  group_by(Method) %>%
  do({
    
    fit <- lm(log(Mean_RMSE) ~ log(SampleSize), data = .)
    
    data.frame(
      ContractionRate = -coef(fit)[2],
      R_Squared = summary(fit)$r.squared,
      Adj_R_Squared = summary(fit)$adj.r.squared
    )
    
  })

print(rates)
###############################################################################
# ADD FITTED VALUES
###############################################################################

df_fit <- df %>%
  group_by(Method) %>%
  do({
    
    fit <- lm(log(Mean_RMSE) ~ log(SampleSize), data = .)
    
    data.frame(
      SampleSize = .$SampleSize,
      Mean_RMSE = .$Mean_RMSE,
      Fitted = exp(predict(fit)),
      Method = unique(.$Method)
    )
    
  })

###############################################################################
# PLOT
###############################################################################

p <- ggplot(df_fit,
            aes(x = SampleSize,
                y = Mean_RMSE,
                colour = Method)) +
  
  geom_point(size = 2.5) +
  
  geom_line(size = 1) +
  
  geom_line(aes(y = Fitted),
            linetype = "dashed",
            linewidth = 0.8) +
  
  scale_x_log10() +
  
  labs(
    x = "Sample Size (log scale)",
    y = "RMSE",
    colour = "Method"
  ) +
  
  theme_bw(base_size = 14) +
  
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

###############################################################################
# SAVE PDF FOR OVERLEAF
###############################################################################

ggsave(
  filename = "Contraction_Rates.pdf",
  plot = p,
  width = 8,
  height = 5
)

###############################################################################
# SAVE RATES TABLE
###############################################################################

write.csv(
  rates,
  "Contraction_Rates.csv",
  row.names = FALSE
)

###############################################################################
# DISPLAY
###############################################################################

print(p)
rates