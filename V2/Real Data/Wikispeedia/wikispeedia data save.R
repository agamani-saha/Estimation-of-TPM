# =========================================================
# WIKISPEEDIA
#
# TOP 100 MOST VISITED PAGES
#
# FULL / TRAIN / TEST COUNT MATRICES
# FULL / TRAIN / TEST TPMs
#
# TRAIN = FIRST 70% OF PATHS/ROWS
# TEST  = REMAINING 30% OF PATHS/ROWS
#
# ORDERING:
# 1. Largest diagonal page first
# 2. Recursive nearest-neighbour ordering
# 3. Connectivity = M(i,j) + M(j,i)
# 4. Same row/column order everywhere
#
# =========================================================


# =========================================================
# 0. LOAD LIBRARIES
# =========================================================

library(data.table)
library(Matrix)


# =========================================================
# 1. READ PATHS
# =========================================================

D <- fread(
  "paths_finished.tsv",
  sep = "\t",
  header = FALSE,
  skip = 16
)

colnames(D) <- c(
  "user",
  "timestamp",
  "duration",
  "path",
  "rating"
)


# =========================================================
# 2. SPLIT PATHS/ROWS: 70% TRAIN / 30% TEST
# =========================================================

# Total number of paths
n_paths <- nrow(D)

# Number of training paths
n_train_paths <- floor(
  0.70 * n_paths
)

# Number of test paths
n_test_paths <- n_paths - n_train_paths


# First 70% of paths -> training
D_train <- D[
  seq_len(n_train_paths),
]


# Remaining 30% of paths -> testing
D_test <- D[
  seq.int(
    n_train_paths + 1,
    n_paths
  ),
]


# Check split
cat("\n========================================\n")
cat("DATA SPLIT\n")
cat("========================================\n")

cat(
  "Total paths:",
  n_paths,
  "\n"
)

cat(
  "Training paths:",
  nrow(D_train),
  "\n"
)

cat(
  "Test paths:",
  nrow(D_test),
  "\n"
)


# =========================================================
# 3. EXTRACT ALL PAGE APPEARANCES FROM FULL DATA
# =========================================================

all_pages_list <- vector(
  "list",
  nrow(D)
)


for(i in seq_len(nrow(D))){
  
  pages_i <- strsplit(
    D$path[i],
    ";",
    fixed = TRUE
  )[[1]]
  
  # Remove backtracking symbol
  pages_i <- pages_i[
    pages_i != "<"
  ]
  
  all_pages_list[[i]] <- pages_i
}


# Combine all pages
all_pages <- unlist(
  all_pages_list,
  use.names = FALSE
)


# =========================================================
# 4. SELECT TOP 100 MOST VISITED PAGES
# =========================================================

page_freq <- sort(
  table(all_pages),
  decreasing = TRUE
)

# top_pages <- names(
#   page_freq
# )[1:100]



top_pages <- names(
  page_freq
)[1:300]


cat("\n========================================\n")
cat("TOP PAGES\n")
cat("========================================\n")

cat(
  "Top pages selected:",
  length(top_pages),
  "\n"
)


# =========================================================
# 5. FUNCTION TO EXTRACT TRANSITIONS
# =========================================================

extract_transitions <- function(D_subset) {
  
  transition_list <- vector(
    "list",
    nrow(D_subset)
  )
  
  
  for(i in seq_len(nrow(D_subset))){
    
    # Split path into pages
    pages_i <- strsplit(
      D_subset$path[i],
      ";",
      fixed = TRUE
    )[[1]]
    
    
    # Remove "<"
    pages_i <- pages_i[
      pages_i != "<"
    ]
    
    
    # Skip paths with fewer than two pages
    if(length(pages_i) < 2){
      next
    }
    
    
    # Consecutive transitions
    transition_list[[i]] <- data.table(
      source = pages_i[
        -length(pages_i)
      ],
      
      target = pages_i[
        -1
      ]
    )
  }
  
  
  # Combine all transitions
  transitions <- rbindlist(
    transition_list,
    fill = TRUE
  )
  
  
  return(transitions)
}


# =========================================================
# 6. EXTRACT FULL TRANSITIONS
# =========================================================

Transitions_full <- extract_transitions(
  D
)


cat("\n========================================\n")
cat("FULL TRANSITIONS\n")
cat("========================================\n")

cat(
  "Total full transitions:",
  nrow(Transitions_full),
  "\n"
)


# Keep only transitions among top 100 pages

Transitions_full_top <- Transitions_full[
  
  source %in% top_pages &
    target %in% top_pages
  
]


cat(
  "Full transitions retained:",
  nrow(Transitions_full_top),
  "\n"
)


# =========================================================
# 7. EXTRACT TRAIN TRANSITIONS
# =========================================================

Transitions_train <- extract_transitions(
  D_train
)


Transitions_train_top <- Transitions_train[
  
  source %in% top_pages &
    target %in% top_pages
  
]


cat("\n========================================\n")
cat("TRAIN TRANSITIONS\n")
cat("========================================\n")

cat(
  "Training transitions retained:",
  nrow(Transitions_train_top),
  "\n"
)


# =========================================================
# 8. EXTRACT TEST TRANSITIONS
# =========================================================

Transitions_test <- extract_transitions(
  D_test
)


Transitions_test_top <- Transitions_test[
  
  source %in% top_pages &
    target %in% top_pages
  
]


cat("\n========================================\n")
cat("TEST TRANSITIONS\n")
cat("========================================\n")

cat(
  "Test transitions retained:",
  nrow(Transitions_test_top),
  "\n"
)


# =========================================================
# 9. PAGE IDS
# =========================================================

pages <- top_pages

N <- length(pages)


page_id <- seq_len(N)

names(page_id) <- pages


# =========================================================
# 10. FUNCTION TO CREATE COUNT MATRIX
# =========================================================

create_count_matrix <- function(
    Transitions_top,
    page_id,
    pages,
    N
) {
  
  CountMat <- sparseMatrix(
    
    i = page_id[
      Transitions_top$source
    ],
    
    j = page_id[
      Transitions_top$target
    ],
    
    x = 1,
    
    dims = c(N, N),
    
    dimnames = list(
      pages,
      pages
    )
  )
  
  return(CountMat)
}


# =========================================================
# 11. FULL COUNT MATRIX
# =========================================================

CountMat_full <- create_count_matrix(
  
  Transitions_top = Transitions_full_top,
  
  page_id = page_id,
  
  pages = pages,
  
  N = N
)


# =========================================================
# 12. TRAIN COUNT MATRIX
# =========================================================

CountMat_train <- create_count_matrix(
  
  Transitions_top = Transitions_train_top,
  
  page_id = page_id,
  
  pages = pages,
  
  N = N
)


# =========================================================
# 13. TEST COUNT MATRIX
# =========================================================

CountMat_test <- create_count_matrix(
  
  Transitions_top = Transitions_test_top,
  
  page_id = page_id,
  
  pages = pages,
  
  N = N
)


# =========================================================
# CHECK COUNT MATRIX DIMENSIONS
# =========================================================

cat("\n========================================\n")
cat("COUNT MATRIX DIMENSIONS\n")
cat("========================================\n")

cat(
  "Full:",
  dim(CountMat_full),
  "\n"
)

cat(
  "Train:",
  dim(CountMat_train),
  "\n"
)

cat(
  "Test:",
  dim(CountMat_test),
  "\n"
)


# =========================================================
# 14. CHECK FULL = TRAIN + TEST
# =========================================================

CountMat_check <- all(
  
  as.matrix(CountMat_full) ==
    
    as.matrix(CountMat_train) +
    as.matrix(CountMat_test)
  
)


cat("\n========================================\n")
cat("COUNT MATRIX CHECK\n")
cat("========================================\n")

cat(
  "Full = Train + Test:",
  CountMat_check,
  "\n"
)

# =========================================================
# 14. REMOVE INVALID PAGES / STATES
#
# Remove a page if:
# 1. Its name contains "%"
# 2. Its TRAIN row is entirely zero
# 3. Its TEST row is entirely zero
#
# The same rows AND columns are removed from ALL matrices
# =========================================================


# Convert count matrices to ordinary matrices
CountMat_full  <- as.matrix(CountMat_full)
CountMat_train <- as.matrix(CountMat_train)
CountMat_test  <- as.matrix(CountMat_test)


# ---------------------------------------------------------
# 1. Identify rows containing "%" in the page name
# ---------------------------------------------------------

remove_percent <- grepl(
  "%",
  rownames(CountMat_full),
  fixed = TRUE
)


# ---------------------------------------------------------
# 2. Identify all-zero rows in TRAIN matrix
# ---------------------------------------------------------

zero_train_rows <- rowSums(
  CountMat_train
) == 0


# ---------------------------------------------------------
# 3. Identify all-zero rows in TEST matrix
# ---------------------------------------------------------

zero_test_rows <- rowSums(
  CountMat_test
) == 0


# ---------------------------------------------------------
# 4. Combine all removal conditions
# ---------------------------------------------------------

remove_states <-
  remove_percent |
  zero_train_rows |
  zero_test_rows


# States to retain
keep_states <- !remove_states


# ---------------------------------------------------------
# 5. Display removed states
# ---------------------------------------------------------

cat("\n========================================\n")
cat("STATE FILTERING\n")
cat("========================================\n")

cat(
  "Original number of states:",
  nrow(CountMat_full),
  "\n"
)

cat(
  "States containing %:",
  sum(remove_percent),
  "\n"
)

cat(
  "States with all-zero TRAIN row:",
  sum(zero_train_rows),
  "\n"
)

cat(
  "States with all-zero TEST row:",
  sum(zero_test_rows),
  "\n"
)

cat(
  "Total states removed:",
  sum(remove_states),
  "\n"
)

cat(
  "States retained:",
  sum(keep_states),
  "\n"
)


# Optional: print names of removed pages

removed_pages <- rownames(
  CountMat_full
)[remove_states]

cat("\nRemoved pages:\n")

print(
  removed_pages
)


# ---------------------------------------------------------
# 6. Remove the same rows and columns
#    from ALL COUNT MATRICES
# ---------------------------------------------------------

CountMat_full <-
  CountMat_full[
    keep_states,
    keep_states,
    drop = FALSE
  ]


CountMat_train <-
  CountMat_train[
    keep_states,
    keep_states,
    drop = FALSE
  ]


CountMat_test <-
  CountMat_test[
    keep_states,
    keep_states,
    drop = FALSE
  ]


# Update pages and N

pages <- rownames(
  CountMat_full
)

N <- length(pages)


# ---------------------------------------------------------
# 7. Recreate page IDs
# ---------------------------------------------------------

page_id <- seq_len(N)

names(page_id) <- pages


# =========================================================
# 15. CHECK FULL = TRAIN + TEST AFTER FILTERING
# =========================================================

CountMat_check <- all(
  CountMat_full ==
    CountMat_train +
    CountMat_test
)


cat("\n========================================\n")
cat("COUNT MATRIX CHECK AFTER FILTERING\n")
cat("========================================\n")

cat(
  "Full = Train + Test:",
  CountMat_check,
  "\n"
)



# =========================================================
# 15. FUNCTION TO CONVERT COUNT MATRIX TO TPM
# =========================================================

count_to_tpm <- function(CountMat) {
  
  # Convert sparse matrix to ordinary matrix
  CountMat <- as.matrix(
    CountMat
  )
  
  
  # Row sums
  row_totals <- rowSums(
    CountMat
  )
  
  
  # Initialize TPM
  TPM <- matrix(
    0,
    nrow = nrow(CountMat),
    ncol = ncol(CountMat),
    dimnames = dimnames(CountMat)
  )
  
  
  # Rows having outgoing transitions
  valid_rows <- row_totals > 0
  
  
  # Row-wise normalization
  TPM[valid_rows, ] <-
    CountMat[
      valid_rows,
      ,
      drop = FALSE
    ] /
    row_totals[
      valid_rows
    ]
  
  
  return(TPM)
}


# =========================================================
# 16. FULL TPM
# =========================================================

TPM_full <- count_to_tpm(
  CountMat_full
)


# =========================================================
# 17. TRAIN TPM
# =========================================================

TPM_train <- count_to_tpm(
  CountMat_train
)


# =========================================================
# 18. TEST TPM
# =========================================================

TPM_test <- count_to_tpm(
  CountMat_test
)


# =========================================================
# CHECK TPM DIMENSIONS
# =========================================================

cat("\n========================================\n")
cat("TPM DIMENSIONS\n")
cat("========================================\n")

cat(
  "Full TPM:",
  dim(TPM_full),
  "\n"
)

cat(
  "Train TPM:",
  dim(TPM_train),
  "\n"
)

cat(
  "Test TPM:",
  dim(TPM_test),
  "\n"
)


# =========================================================
# 19. RECURSIVE NEAREST-NEIGHBOUR ORDERING
# =========================================================

# Ordering is determined ONLY from the full count matrix

M <- as.matrix(
  CountMat_full
)


# ---------------------------------------------------------
# Starting node:
# Page with largest diagonal entry
# ---------------------------------------------------------

root <- which.max(
  diag(M)
)


# Initialize ordering vector

ord <- integer(
  N
)


ord[1] <- root


# Remaining pages

remaining <- setdiff(
  seq_len(N),
  root
)


# Current page

current <- root


# ---------------------------------------------------------
# RECURSIVELY SELECT STRONGEST NEIGHBOUR
# ---------------------------------------------------------

for(k in 2:N){
  
  # Connectivity between current page and
  # every remaining page
  
  w <-
    M[current, remaining] +
    M[remaining, current]
  
  
  # If no direct connection exists
  if(max(w) == 0){
    
    # Choose remaining page with maximum
    # total connectivity
    
    strength <-
      rowSums(M)[remaining] +
      colSums(M)[remaining]
    
    
    next_node <-
      remaining[
        which.max(strength)
      ]
    
  } else {
    
    # Choose strongest neighbour
    
    next_node <-
      remaining[
        which.max(w)
      ]
  }
  
  
  # Add selected page to ordering
  
  ord[k] <- next_node
  
  
  # Remove selected page
  
  remaining <- setdiff(
    remaining,
    next_node
  )
  
  
  # Update current page
  
  current <- next_node
}


# =========================================================
# 20. CHECK ORDERING
# =========================================================

cat("\n========================================\n")
cat("ORDERING CHECK\n")
cat("========================================\n")

cat(
  "Length of ordering:",
  length(ord),
  "\n"
)

cat(
  "Unique elements:",
  length(unique(ord)),
  "\n"
)

cat(
  "Ordering valid:",
  identical(
    sort(ord),
    seq_len(N)
  ),
  "\n"
)


# =========================================================
# 21. APPLY SAME ORDER TO ALL MATRICES
# =========================================================

# Count matrices

CountMat_full <-
  CountMat_full[
    ord,
    ord
  ]


CountMat_train <-
  CountMat_train[
    ord,
    ord
  ]


CountMat_test <-
  CountMat_test[
    ord,
    ord
  ]


# TPMs

TPM_full <-
  TPM_full[
    ord,
    ord
  ]


TPM_train <-
  TPM_train[
    ord,
    ord
  ]


TPM_test <-
  TPM_test[
    ord,
    ord
  ]


# =========================================================
# 22. FINAL CHECK OF DIMENSIONS
# =========================================================

cat("\n========================================\n")
cat("FINAL MATRIX DIMENSIONS\n")
cat("========================================\n")

cat(
  "CountMat_full:",
  dim(CountMat_full),
  "\n"
)

cat(
  "CountMat_train:",
  dim(CountMat_train),
  "\n"
)

cat(
  "CountMat_test:",
  dim(CountMat_test),
  "\n"
)

cat(
  "TPM_full:",
  dim(TPM_full),
  "\n"
)

cat(
  "TPM_train:",
  dim(TPM_train),
  "\n"
)

cat(
  "TPM_test:",
  dim(TPM_test),
  "\n"
)


# =========================================================
# 23. CHECK TPM ROW SUMS
# =========================================================

cat("\n========================================\n")
cat("TPM ROW SUM CHECKS\n")
cat("========================================\n")

cat(
  "Full TPM row sums:\n"
)

print(
  rowSums(TPM_full)
)


cat(
  "\nTrain TPM row sums:\n"
)

print(
  rowSums(TPM_train)
)


cat(
  "\nTest TPM row sums:\n"
)

print(
  rowSums(TPM_test)
)


# =========================================================
# 24. SAVE COUNT MATRICES
# =========================================================

write.csv(
  as.matrix(CountMat_full),
  "Wikipedia_CountMat_full.csv",
  row.names = TRUE
)


write.csv(
  as.matrix(CountMat_train),
  "Wikipedia_CountMat_train70.csv",
  row.names = TRUE
)


write.csv(
  as.matrix(CountMat_test),
  "Wikipedia_CountMat_test30.csv",
  row.names = TRUE
)


# =========================================================
# 25. SAVE TPMs
# =========================================================

write.csv(
  TPM_full,
  "Wikipedia_TPM_full.csv",
  row.names = TRUE
)


write.csv(
  TPM_train,
  "Wikipedia_TPM_train70.csv",
  row.names = TRUE
)


write.csv(
  TPM_test,
  "Wikipedia_TPM_test30.csv",
  row.names = TRUE
)


# =========================================================
# 26. FINAL SUMMARY
# =========================================================

cat("\n========================================\n")
cat("ALL FILES SAVED SUCCESSFULLY\n")
cat("========================================\n")

cat(
  "\nCount matrices:\n"
)

cat(
  "1. Wikipedia_CountMat_full.csv\n"
)

cat(
  "2. Wikipedia_CountMat_train70.csv\n"
)

cat(
  "3. Wikipedia_CountMat_test30.csv\n"
)


cat(
  "\nTPMs:\n"
)

cat(
  "1. Wikipedia_TPM_full.csv\n"
)

cat(
  "2. Wikipedia_TPM_train70.csv\n"
)

cat(
  "3. Wikipedia_TPM_test30.csv\n"
)