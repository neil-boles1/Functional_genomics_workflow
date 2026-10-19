library(openxlsx)

# ------------------------------------
# ER gene lists
# ------------------------------------

er_files <- c(
  Loop     = "ER_loop_genes.txt",
  Anchor   = "ER_anchor_genes.txt",
  Enclosed = "ER_enclosed_genes.txt"
)

# ------------------------------------
# CHD cluster files
# ------------------------------------

cluster_files <- list.files(
  path = "./Clusters",
  pattern = "\\.txt$",
  full.names = TRUE
)

cluster_names <- sub(
  "\\.txt$",
  "",
  basename(cluster_files)
)

# ------------------------------------
# Read ER gene lists
# ------------------------------------

ER <- lapply(
  er_files,
  function(x)
    unique(scan(x,
                what = character(),
                quiet = TRUE))
)

# ------------------------------------
# Read CHD clusters
# ------------------------------------

CHD <- lapply(
  cluster_files,
  function(x)
    unique(scan(x,
                what = character(),
                quiet = TRUE))
)

names(CHD) <- cluster_names

# ------------------------------------
# Overlap matrix
# ------------------------------------

overlap_mat <- matrix(
  nrow = length(ER),
  ncol = length(CHD),
  dimnames = list(
    names(ER),
    names(CHD)
  )
)

for(i in seq_along(ER)){
  
  for(j in seq_along(CHD)){
    
    overlap_mat[i,j] <- length(
      intersect(
        ER[[i]],
        CHD[[j]]
      )
    )
    
  }
}

overlap_df <- as.data.frame(overlap_mat)

# ------------------------------------
# Save Excel file
# ------------------------------------

write.xlsx(
  overlap_df,
  file = "ER_CHD_overlap_counts.xlsx",
  rowNames = TRUE
)