library(readxl)
library(writexl)

# ============================================================
# FUNCTION TO CREATE TRANSITION MATRICES
# ============================================================

create_transition_matrix <- function(data,
                                     min_val = 0,
                                     max_val = 1000,
                                     progress_every = 200) {
  
  # Convert to matrix
  data <- as.matrix(data)
  
  # Store valid transitions
  transitions <- data.frame(
    from = numeric(),
    to = numeric()
  )
  
  total_rows <- nrow(data)
  
  # Loop through each row independently
  for (i in 1:total_rows) {
    
    # Print progress
    if (i %% progress_every == 0 || i == total_rows) {
      cat("Processed row:", i, "of", total_rows, "\n")
    }
    
    # Extract values from the current row
    row_vals <- as.numeric(data[i, ])
    
    # Remove NA values
    row_vals <- row_vals[!is.na(row_vals)]
    
    # Need at least 2 values for a transition
    if (length(row_vals) < 2) next
    
    # Create transitions within the row only
    from_states <- row_vals[-length(row_vals)]
    to_states   <- row_vals[-1]
    
    # Keep only transitions within allowed range
    valid_idx <- from_states >= min_val &
      from_states <= max_val &
      to_states >= min_val &
      to_states <= max_val
    
    temp <- data.frame(
      from = from_states[valid_idx],
      to   = to_states[valid_idx]
    )
    
    transitions <- rbind(transitions, temp)
  }
  
  # Create transition count matrix
  transition_counts <- table(
    transitions$from,
    transitions$to
  )
  
  # Convert counts to probabilities row-wise
  transition_probs <- prop.table(
    transition_counts,
    margin = 1
  )
  
  return(list(
    counts = transition_counts,
    probabilities = transition_probs
  ))
}


# ============================================================
# READ DATA
# ============================================================

data <- read.csv(
  "time_series_covid19_deaths_US.csv"
)


# ============================================================
# EXTRACT COLUMNS 265 TO 415
# ============================================================

df <- as.matrix(
  data[, 265:415]
)


# ============================================================
# FULL DATA TPM
# ============================================================

cat("\n========================================\n")
cat("CREATING FULL DATA TPM\n")
cat("========================================\n")

result <- create_transition_matrix(
  df,
  min_val = 0,
  max_val = 1000,
  progress_every = 200
)


# Convert matrices to data frames
tpm_df <- as.data.frame.matrix(
  result$probabilities
)

count_full_df <- as.data.frame.matrix(
  result$counts
)


# Save full probability matrix
write.csv(
  tpm_df,
  "transition_probability_matrix_full.csv",
  row.names = TRUE
)


# Save full count matrix
write.csv(
  count_full_df,
  "transition_count_matrix_full.csv",
  row.names = TRUE
)


# ============================================================
# RANDOM SPLIT: 70% TRAIN AND 30% TEST
# ============================================================

total_locations <- nrow(df)


# Number of training locations
n_train <- floor(
  0.70 * total_locations
)


# Number of test locations
n_test <- total_locations - n_train


# ============================================================
# SET RANDOM SEED FOR REPRODUCIBILITY
# ============================================================

set.seed(123)


# ============================================================
# RANDOMLY SELECT 70% OF LOCATIONS FOR TRAINING
# ============================================================

train_indices <- sample(
  1:total_locations,
  size = n_train,
  replace = FALSE
)


# ============================================================
# REMAINING 30% OF LOCATIONS FOR TESTING
# ============================================================

test_indices <- setdiff(
  1:total_locations,
  train_indices
)


# ============================================================
# CREATE TRAINING AND TEST DATASETS
# ============================================================

df_train <- df[
  train_indices,
  ,
  drop = FALSE
]


df_test <- df[
  test_indices,
  ,
  drop = FALSE
]


# ============================================================
# DISPLAY DATA SPLIT INFORMATION
# ============================================================

cat("\n========================================\n")
cat("RANDOM DATA SPLIT\n")
cat("========================================\n")

cat("Total number of locations:", total_locations, "\n")
cat("Training locations:", n_train, "\n")
cat("Testing locations:", n_test, "\n")


# ============================================================
# TRAINING TPM: RANDOM 70% OF LOCATIONS
# ============================================================

cat("\n========================================\n")
cat("CREATING TRAINING TPM\n")
cat("========================================\n")

result_train <- create_transition_matrix(
  df_train,
  min_val = 0,
  max_val = 1000,
  progress_every = 200
)


# Convert matrices to data frames
tpm_train_df <- as.data.frame.matrix(
  result_train$probabilities
)

count_train_df <- as.data.frame.matrix(
  result_train$counts
)


# Save training TPM
write.csv(
  tpm_train_df,
  "transition_probability_matrix_train70.csv",
  row.names = TRUE
)


# Save training count matrix
write.csv(
  count_train_df,
  "transition_count_matrix_train70.csv",
  row.names = TRUE
)


# ============================================================
# TEST TPM: RANDOM REMAINING 30% OF LOCATIONS
# ============================================================

cat("\n========================================\n")
cat("CREATING TEST TPM\n")
cat("========================================\n")

result_test <- create_transition_matrix(
  df_test,
  min_val = 0,
  max_val = 1000,
  progress_every = 200
)


# Convert matrices to data frames
tpm_test_df <- as.data.frame.matrix(
  result_test$probabilities
)

count_test_df <- as.data.frame.matrix(
  result_test$counts
)


# Save test TPM
write.csv(
  tpm_test_df,
  "transition_probability_matrix_test30.csv",
  row.names = TRUE
)


# Save test count matrix
write.csv(
  count_test_df,
  "transition_count_matrix_test30.csv",
  row.names = TRUE
)


# ============================================================
# SAVE TRAIN AND TEST INDICES
# ============================================================

write.csv(
  data.frame(
    train_row_index = train_indices
  ),
  "training_row_indices.csv",
  row.names = FALSE
)


write.csv(
  data.frame(
    test_row_index = test_indices
  ),
  "testing_row_indices.csv",
  row.names = FALSE
)


# ============================================================
# FINAL SUMMARY
# ============================================================

cat("\n========================================\n")
cat("ALL FILES SAVED SUCCESSFULLY\n")
cat("========================================\n")

cat("\nTPM files:\n")
cat("1. transition_probability_matrix_full.csv\n")
cat("2. transition_probability_matrix_train70.csv\n")
cat("3. transition_probability_matrix_test30.csv\n")

cat("\nCount matrix files:\n")
cat("1. transition_count_matrix_full.csv\n")
cat("2. transition_count_matrix_train70.csv\n")
cat("3. transition_count_matrix_test30.csv\n")

cat("\nRandom split index files:\n")
cat("1. training_row_indices.csv\n")
cat("2. testing_row_indices.csv\n")

cat("\nTotal locations:", total_locations, "\n")
cat("Training locations:", n_train, "\n")
cat("Test locations:", n_test, "\n")

cat("\nRandom seed used: 123\n")