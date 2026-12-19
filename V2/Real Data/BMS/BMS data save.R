# ============================================================
# BMS WEBVIEW-2 DATA
# FAST TOP-LEFT HEAVY TOP-100 STATE SELECTION
# ============================================================


# ============================================================
# 1. SETTINGS
# ============================================================

file_path <- "Transactional_BMS-WebView-2.csv"

set.seed(12345)

train_prop <- 0.70

top_n <- 100


# ============================================================
# 2. PACKAGE
# ============================================================

library(Matrix)


# ============================================================
# 3. READ DATA
# ============================================================

dat <- read.csv(
  file_path,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)

cat(
  "============================================\n",
  "DATA INFORMATION\n",
  "============================================\n",
  sep = ""
)

cat(
  "Original number of sessions:",
  nrow(dat),
  "\n"
)

cat(
  "Number of columns:",
  ncol(dat),
  "\n"
)


# ============================================================
# 4. CONVERT TO CHARACTER MATRIX
# ============================================================

dat <- as.matrix(dat)

storage.mode(dat) <- "character"


# ============================================================
# 5. CREATE SESSION PATHS
# ============================================================

paths <- lapply(
  seq_len(nrow(dat)),
  function(i) {
    
    x <- trimws(dat[i, ])
    
    x[
      !is.na(x) &
        x != ""
    ]
  }
)


# Keep sessions with at least two pages

paths <- paths[
  lengths(paths) >= 2
]


cat(
  "Sessions with at least 2 pages:",
  length(paths),
  "\n"
)


# ============================================================
# 6. CREATE ALL CONSECUTIVE TRANSITIONS
# ============================================================

# For:
#
# A -> B -> C -> D
#
# transitions are:
#
# A -> B
# B -> C
# C -> D


transition_from <- unlist(
  lapply(
    paths,
    function(x) {
      
      x[-length(x)]
    }
  ),
  use.names = FALSE
)


transition_to <- unlist(
  lapply(
    paths,
    function(x) {
      
      x[-1]
    }
  ),
  use.names = FALSE
)


cat(
  "\n============================================\n",
  "TRANSITION INFORMATION\n",
  "============================================\n",
  sep = ""
)

cat(
  "Total consecutive transitions:",
  length(transition_from),
  "\n"
)


# ============================================================
# 7. PAGE FREQUENCY
# ============================================================

all_pages_vector <- unlist(
  paths,
  use.names = FALSE
)


page_frequency_table <- table(
  all_pages_vector
)


all_pages <- names(
  page_frequency_table
)


n_pages <- length(
  all_pages
)


page_frequency <- as.numeric(
  page_frequency_table
)

names(page_frequency) <- all_pages


cat(
  "Total distinct pages:",
  n_pages,
  "\n"
)


# ============================================================
# 8. CONVERT PAGE NAMES TO INTEGER IDs
# ============================================================

# Character matching is expensive.
# Use integer IDs for all calculations.

page_id <- setNames(
  seq_along(all_pages),
  all_pages
)


from_id <- unname(
  page_id[
    transition_from
  ]
)


to_id <- unname(
  page_id[
    transition_to
  ]
)


# ============================================================
# 9. CREATE SPARSE TRANSITION MATRIX
# ============================================================

# Only observed transitions are stored.

All_Count <- sparseMatrix(
  i = from_id,
  j = to_id,
  x = 1,
  dims = c(
    n_pages,
    n_pages
  )
)


rownames(All_Count) <- all_pages

colnames(All_Count) <- all_pages


# ============================================================
# 10. CALCULATE PAGE CONNECTIVITY
# ============================================================

incoming_total <- as.numeric(
  colSums(
    All_Count
  )
)


outgoing_total <- as.numeric(
  rowSums(
    All_Count
  )
)


# Total connectivity of each page

total_connectivity <-
  incoming_total +
  outgoing_total


# ============================================================
# 11. SELECT FIRST PAGE
# ============================================================

# FIRST PAGE IS ALSO SELECTED USING THE SAME PRINCIPLE:
#
# maximum incoming + outgoing connectivity


first_id <- which.max(
  total_connectivity
)


selected_id <- first_id


# ============================================================
# 12. INITIAL CANDIDATE SCORES
# ============================================================

# Score of every page with State 1:
#
# State 1 -> candidate
# +
# candidate -> State 1


candidate_score <-
  as.numeric(
    All_Count[
      first_id,
    ]
  ) +
  as.numeric(
    All_Count[
      ,
      first_id
    ]
  )


# State 1 already selected

candidate_score[
  first_id
] <- -Inf


# ============================================================
# 13. FAST SPARSE GREEDY SELECTION
# ============================================================

# State 2:
#   strongest connection with State 1
#
# State 3:
#   strongest connection with States 1 and 2
#
# State 4:
#   strongest connection with States 1, 2 and 3
#
# ...
#
# State 100:
#   strongest connection with States 1,...,99


if (
  top_n > 1
) {
  
  for (
    k in 2:min(top_n, n_pages)
  ) {
    
    # --------------------------------------------------------
    # Find best remaining page
    # --------------------------------------------------------
    
    best_id <- which.max(
      candidate_score
    )
    
    
    # --------------------------------------------------------
    # Add page
    # --------------------------------------------------------
    
    selected_id <- c(
      selected_id,
      best_id
    )
    
    
    # --------------------------------------------------------
    # OUTGOING:
    #
    # best_id -> candidate
    #
    # summary() gives i, j, x
    # --------------------------------------------------------
    
    outgoing <- summary(
      All_Count[
        best_id,
        ,
        drop = FALSE
      ]
    )
    
    
    if (
      nrow(outgoing) > 0
    ) {
      
      # Because this is a 1-row matrix,
      # summary() column j is the original
      # column index.
      
      candidate_score[
        outgoing$j
      ] <-
        candidate_score[
          outgoing$j
        ] +
        outgoing$x
    }
    
    
    # --------------------------------------------------------
    # INCOMING:
    #
    # candidate -> best_id
    # --------------------------------------------------------
    
    incoming <- summary(
      All_Count[
        ,
        best_id,
        drop = FALSE
      ]
    )
    
    
    if (
      nrow(incoming) > 0
    ) {
      
      # Here i is the original row index.
      
      candidate_score[
        incoming$i
      ] <-
        candidate_score[
          incoming$i
        ] +
        incoming$x
    }
    
    
    # --------------------------------------------------------
    # Prevent already-selected pages from being selected
    # again
    # --------------------------------------------------------
    
    candidate_score[
      selected_id
    ] <- -Inf
  }
}


# ============================================================
# 14. CHECK NUMBER OF SELECTED STATES
# ============================================================

required_states <- min(
  top_n,
  n_pages
)


if (
  length(selected_id) !=
  required_states
) {
  
  stop(
    "Incorrect number of selected states."
  )
}


# ============================================================
# 15. SELECTED PAGE NAMES
# ============================================================

selected_pages <- all_pages[
  selected_id
]


# ============================================================
# 16. EXTRACT SELECTED 100 x 100 MATRIX
# ============================================================

# Keep sparse while extracting.

Selected_Count_Sparse <- All_Count[
  selected_id,
  selected_id,
  drop = FALSE
]


# Only 100 x 100, so dense conversion is harmless.

Selected_Count <- as.matrix(
  Selected_Count_Sparse
)


# ============================================================
# 17. STATE NAMES
# ============================================================

state_names <- as.character(
  seq_along(
    selected_pages
  )
)


rownames(
  Selected_Count
) <- state_names


colnames(
  Selected_Count
) <- state_names


# ============================================================
# 18. STATE MAPPING
# ============================================================

state_mapping <- data.frame(
  
  Assigned_State =
    seq_along(
      selected_pages
    ),
  
  Original_Page =
    selected_pages,
  
  Total_Connectivity =
    total_connectivity[
      selected_id
    ],
  
  Incoming_Transitions =
    incoming_total[
      selected_id
    ],
  
  Outgoing_Transitions =
    outgoing_total[
      selected_id
    ],
  
  Internal_Transitions =
    rowSums(
      Selected_Count
    ),
  
  Total_Page_Frequency =
    page_frequency[
      selected_id
    ],
  
  stringsAsFactors = FALSE
)


# ============================================================
# 19. CHECK SELECTION
# ============================================================

cat(
  "\n============================================\n",
  "TOP-LEFT BLOCK SELECTION\n",
  "============================================\n",
  sep = ""
)

cat(
  "Total distinct pages:",
  n_pages,
  "\n"
)

cat(
  "Selected states:",
  length(selected_pages),
  "\n"
)

cat(
  "First page:",
  selected_pages[1],
  "\n"
)

cat(
  "First page total connectivity:",
  total_connectivity[
    selected_id[1]
  ],
  "\n"
)

cat(
  "Transitions inside selected block:",
  sum(
    Selected_Count
  ),
  "\n"
)


cat(
  "\nFIRST 20 STATES\n",
  "--------------------------------------------\n",
  sep = ""
)

print(
  state_mapping[
    1:min(
      20,
      nrow(state_mapping)
    ),
  ],
  row.names = FALSE
)


# ============================================================
# 20. SAVE STATE MAPPING
# ============================================================

write.csv(
  state_mapping,
  "BMS_WebView2_State_Mapping_Top100_Transition.csv",
  row.names = FALSE
)


# ============================================================
# 21. SELECTED PAGE LOOKUP
# ============================================================

selected_lookup <- logical(
  n_pages
)


selected_lookup[
  selected_id
] <- TRUE


# ============================================================
# 22. RETAIN SESSIONS CONTAINING SELECTED PAGES
# ============================================================

has_selected_page <- vapply(
  paths,
  function(path) {
    
    ids <- unname(
      page_id[path]
    )
    
    any(
      selected_lookup[
        ids
      ]
    )
  },
  logical(1)
)


filtered_paths <- paths[
  has_selected_page
]


cat(
  "\n============================================\n",
  "SESSION FILTERING\n",
  "============================================\n",
  sep = ""
)

cat(
  "Original sessions:",
  length(paths),
  "\n"
)

cat(
  "Retained sessions:",
  length(filtered_paths),
  "\n"
)


# ============================================================
# 23. RANDOM TRAIN / TEST SPLIT
# ============================================================

n_sessions <- length(
  filtered_paths
)


train_n <- floor(
  train_prop *
    n_sessions
)


random_order <- sample.int(
  n_sessions
)


train_indices <- random_order[
  seq_len(
    train_n
  )
]


if (
  train_n < n_sessions
) {
  
  test_indices <- random_order[
    (train_n + 1):n_sessions
  ]
  
} else {
  
  test_indices <- integer(
    0
  )
}


train_paths <- filtered_paths[
  train_indices
]


test_paths <- filtered_paths[
  test_indices
]


cat(
  "\n============================================\n",
  "TRAIN / TEST SPLIT\n",
  "============================================\n",
  sep = ""
)

cat(
  "Training sessions:",
  length(train_paths),
  "\n"
)

cat(
  "Test sessions:",
  length(test_paths),
  "\n"
)


# ============================================================
# 24. CREATE STATE NUMBER LOOKUP
# ============================================================

# Original page ID -> selected state number
#
# Example:
#
# original page 83421 -> state 1
# original page 72311 -> state 2
# etc.

state_number <- integer(
  n_pages
)


state_number[
  selected_id
] <- seq_along(
  selected_id
)


# ============================================================
# 25. FAST COUNT MATRIX FUNCTION
# ============================================================

create_count_matrix_fast <- function(
    paths,
    page_id,
    selected_lookup,
    state_number,
    n_states
) {
  
  # ----------------------------------------------------------
  # Convert paths to integer page IDs
  # ----------------------------------------------------------
  
  id_paths <- lapply(
    paths,
    function(path) {
      
      unname(
        page_id[path]
      )
    }
  )
  
  
  # ----------------------------------------------------------
  # Create consecutive transition vectors
  # ----------------------------------------------------------
  
  from_list <- lapply(
    id_paths,
    function(x) {
      
      if (
        length(x) < 2
      ) {
        
        integer(0)
        
      } else {
        
        x[-length(x)]
      }
    }
  )
  
  
  to_list <- lapply(
    id_paths,
    function(x) {
      
      if (
        length(x) < 2
      ) {
        
        integer(0)
        
      } else {
        
        x[-1]
      }
    }
  )
  
  
  from <- unlist(
    from_list,
    use.names = FALSE
  )
  
  
  to <- unlist(
    to_list,
    use.names = FALSE
  )
  
  
  # ----------------------------------------------------------
  # Keep transitions where BOTH endpoints are selected
  # ----------------------------------------------------------
  
  keep <-
    selected_lookup[
      from
    ] &
    selected_lookup[
      to
    ]
  
  
  from <- from[
    keep
  ]
  
  
  to <- to[
    keep
  ]
  
  
  # ----------------------------------------------------------
  # No selected transitions
  # ----------------------------------------------------------
  
  if (
    length(from) == 0
  ) {
    
    M <- matrix(
      0,
      nrow = n_states,
      ncol = n_states
    )
    
  } else {
    
    # --------------------------------------------------------
    # Convert original page IDs to state IDs
    # --------------------------------------------------------
    
    i <- state_number[
      from
    ]
    
    j <- state_number[
      to
    ]
    
    
    # --------------------------------------------------------
    # Sparse aggregation
    # --------------------------------------------------------
    
    M <- sparseMatrix(
      i = i,
      j = j,
      x = 1,
      dims = c(
        n_states,
        n_states
      )
    )
    
    
    # Final matrix is only 100 x 100
    
    M <- as.matrix(
      M
    )
  }
  
  
  # ----------------------------------------------------------
  # State names
  # ----------------------------------------------------------
  
  state_names_local <- as.character(
    seq_len(
      n_states
    )
  )
  
  
  rownames(M) <- state_names_local
  
  colnames(M) <- state_names_local
  
  
  M
}


# ============================================================
# 26. CREATE FULL COUNT MATRIX
# ============================================================

Full_Count <- create_count_matrix_fast(
  paths = filtered_paths,
  page_id = page_id,
  selected_lookup = selected_lookup,
  state_number = state_number,
  n_states = length(selected_id)
)


# ============================================================
# 27. CREATE TRAIN COUNT MATRIX
# ============================================================

Train_Count <- create_count_matrix_fast(
  paths = train_paths,
  page_id = page_id,
  selected_lookup = selected_lookup,
  state_number = state_number,
  n_states = length(selected_id)
)


# ============================================================
# 28. CREATE TEST COUNT MATRIX
# ============================================================

Test_Count <- create_count_matrix_fast(
  paths = test_paths,
  page_id = page_id,
  selected_lookup = selected_lookup,
  state_number = state_number,
  n_states = length(selected_id)
)


# ============================================================
# 29. CREATE TPM FUNCTION
# ============================================================

create_TPM <- function(CountMat) {
  
  row_totals <- rowSums(CountMat)
  
  TPM <- sweep(
    CountMat,
    1,
    row_totals,
    FUN = "/"
  )
  
  # Rows having no outgoing transitions become zero
  TPM[
    !is.finite(TPM)
  ] <- 0
  
  # Preserve row and column names
  dimnames(TPM) <- dimnames(CountMat)
  
  return(TPM)
}
# ============================================================
# 30. CREATE TPMs
# ============================================================

Full_TPM <- create_TPM(
  Full_Count
)


Train_TPM <- create_TPM(
  Train_Count
)


Test_TPM <- create_TPM(
  Test_Count
)


# ============================================================
# 31. VERIFY IDENTICAL ROW/COLUMN NAMES
# ============================================================

stopifnot(
  
  identical(
    rownames(Full_Count),
    state_names
  ),
  
  identical(
    colnames(Full_Count),
    state_names
  ),
  
  identical(
    rownames(Train_Count),
    state_names
  ),
  
  identical(
    colnames(Train_Count),
    state_names
  ),
  
  identical(
    rownames(Test_Count),
    state_names
  ),
  
  identical(
    colnames(Test_Count),
    state_names
  ),
  
  identical(
    rownames(Full_TPM),
    state_names
  ),
  
  identical(
    colnames(Full_TPM),
    state_names
  ),
  
  identical(
    rownames(Train_TPM),
    state_names
  ),
  
  identical(
    colnames(Train_TPM),
    state_names
  ),
  
  identical(
    rownames(Test_TPM),
    state_names
  ),
  
  identical(
    colnames(Test_TPM),
    state_names
  )
)


cat(
  "\nAll matrices have identical row/column names and order.\n"
)


# ============================================================
# 32. FIRST COLUMN CHECK
# ============================================================

first_column_check <- data.frame(
  
  State =
    seq_along(
      selected_pages
    ),
  
  Original_Page =
    selected_pages,
  
  Transitions_To_State_1 =
    Full_Count[
      ,
      "1"
    ],
  
  Transitions_From_State_1 =
    Full_Count[
      "1",
    ],
  
  Internal_Transitions =
    rowSums(
      Selected_Count
    ),
  
  Total_Page_Frequency =
    page_frequency[
      selected_id
    ],
  
  stringsAsFactors = FALSE
)


cat(
  "\n============================================\n",
  "FIRST COLUMN CHECK\n",
  "============================================\n",
  sep = ""
)

print(
  first_column_check,
  row.names = FALSE
)


# ============================================================
# 33. MATRIX DIMENSIONS
# ============================================================

cat(
  "\n============================================\n",
  "MATRIX DIMENSIONS\n",
  "============================================\n",
  sep = ""
)

cat(
  "Full Count :",
  paste(
    dim(Full_Count),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Train Count:",
  paste(
    dim(Train_Count),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Test Count :",
  paste(
    dim(Test_Count),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Full TPM   :",
  paste(
    dim(Full_TPM),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Train TPM  :",
  paste(
    dim(Train_TPM),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Test TPM   :",
  paste(
    dim(Test_TPM),
    collapse = " x "
  ),
  "\n"
)


# ============================================================
# 34. TPM ROW-SUM CHECK
# ============================================================

full_row_sums <- rowSums(
  Full_TPM
)


train_row_sums <- rowSums(
  Train_TPM
)


test_row_sums <- rowSums(
  Test_TPM
)


cat(
  "\n============================================\n",
  "TPM ROW-SUM CHECK\n",
  "============================================\n",
  sep = ""
)

cat(
  "Full rows with outgoing transitions:",
  sum(
    full_row_sums > 0
  ),
  "\n"
)

cat(
  "Training rows with outgoing transitions:",
  sum(
    train_row_sums > 0
  ),
  "\n"
)

cat(
  "Test rows with outgoing transitions:",
  sum(
    test_row_sums > 0
  ),
  "\n"
)


# ============================================================
# 35. SAVE COUNT MATRICES
# ============================================================

write.csv(
  Full_Count,
  "BMS_WebView2_Full_Count_Top100_Transition.csv",
  row.names = TRUE
)


write.csv(
  Train_Count,
  "BMS_WebView2_Train_Count_Top100_Transition.csv",
  row.names = TRUE
)


write.csv(
  Test_Count,
  "BMS_WebView2_Test_Count_Top100_Transition.csv",
  row.names = TRUE
)


# ============================================================
# 36. SAVE TPMs
# ============================================================

write.csv(
  Full_TPM,
  "BMS_WebView2_Full_TPM_Top100_Transition.csv",
  row.names = TRUE
)


write.csv(
  Train_TPM,
  "BMS_WebView2_Train_TPM_Top100_Transition.csv",
  row.names = TRUE
)


write.csv(
  Test_TPM,
  "BMS_WebView2_Test_TPM_Top100_Transition.csv",
  row.names = TRUE
)


# ============================================================
# 37. SAVE STATE MAPPING
# ============================================================

write.csv(
  state_mapping,
  "BMS_WebView2_State_Mapping_Top100_Transition.csv",
  row.names = FALSE
)


# ============================================================
# 38. SAVE RETAINED SESSIONS
# ============================================================

write.csv(
  data.frame(
    Session =
      seq_along(
        filtered_paths
      ),
    
    Path =
      vapply(
        filtered_paths,
        paste,
        collapse = " -> ",
        FUN.VALUE = character(1)
      )
  ),
  "BMS_WebView2_Full_Retained_Sessions.csv",
  row.names = FALSE
)


write.csv(
  data.frame(
    Session =
      seq_along(
        train_paths
      ),
    
    Path =
      vapply(
        train_paths,
        paste,
        collapse = " -> ",
        FUN.VALUE = character(1)
      )
  ),
  "BMS_WebView2_Train_Retained_Sessions.csv",
  row.names = FALSE
)


write.csv(
  data.frame(
    Session =
      seq_along(
        test_paths
      ),
    
    Path =
      vapply(
        test_paths,
        paste,
        collapse = " -> ",
        FUN.VALUE = character(1)
      )
  ),
  "BMS_WebView2_Test_Retained_Sessions.csv",
  row.names = FALSE
)


# ============================================================
# 39. FINAL SUMMARY
# ============================================================

cat(
  "\n============================================\n",
  "FINAL SUMMARY\n",
  "============================================\n",
  sep = ""
)

cat(
  "Selected states:",
  length(selected_pages),
  "\n"
)

cat(
  "First state:",
  selected_pages[1],
  "\n"
)

cat(
  "Transitions inside selected 100 x 100 block:",
  sum(
    Selected_Count
  ),
  "\n"
)

cat(
  "Retained sessions:",
  length(filtered_paths),
  "\n"
)

cat(
  "Training sessions:",
  length(train_paths),
  "\n"
)

cat(
  "Test sessions:",
  length(test_paths),
  "\n"
)

cat(
  "Full transitions:",
  sum(
    Full_Count
  ),
  "\n"
)

cat(
  "Training transitions:",
  sum(
    Train_Count
  ),
  "\n"
)

cat(
  "Test transitions:",
  sum(
    Test_Count
  ),
  "\n"
)

cat(
  "\nCompleted successfully.\n"
)