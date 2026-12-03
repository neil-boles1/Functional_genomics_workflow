library(openxlsx)

# --------------------------
# Load ER gene sets
# --------------------------

ER <- list(
  Loop = scan("ER_loop_genes.txt",
              what = character(),
              quiet = TRUE),
  
  Anchor = scan("ER_anchor_genes.txt",
                what = character(),
                quiet = TRUE),
  
  Enclosed = scan("ER_enclosed_genes.txt",
                  what = character(),
                  quiet = TRUE)
)

# --------------------------
# Load CHD gene sets
# --------------------------

cluster_files <- list.files(
  "Clusters",
  pattern = "\\.txt$",
  full.names = TRUE
)

CHD <- lapply(
  cluster_files,
  function(f)
    scan(f,
         what = character(),
         quiet = TRUE)
)

names(CHD) <- sub(
  "\\.txt$",
  "",
  basename(cluster_files)
)

# --------------------------
# Gene universe
# --------------------------

all_genes <- unique(
  c(
    unlist(ER),
    unlist(CHD)
  )
)

N <- length(all_genes)

# --------------------------
# Matrices
# --------------------------

overlap_mat <- matrix(
  NA,
  nrow = length(ER),
  ncol = length(CHD),
  dimnames = list(names(ER),
                  names(CHD))
)

pval_mat <- overlap_mat

# --------------------------
# Fisher tests
# --------------------------

for(i in seq_along(ER)){
  
  for(j in seq_along(CHD)){
    
    overlap <- length(
      intersect(
        ER[[i]],
        CHD[[j]]
      )
    )
    
    a <- overlap
    
    b <- length(ER[[i]]) - a
    
    c <- length(CHD[[j]]) - a
    
    d <- N - (a + b + c)
    
    fisher_tab <- matrix(
      c(a,b,c,d),
      nrow = 2
    )
    
    p <- fisher.test(
      fisher_tab,
      alternative = "two.sided"
    )$p.value
    
    overlap_mat[i,j] <- a
    pval_mat[i,j] <- p
    
  }
}

# --------------------------
# Save Excel workbook
# --------------------------

wb <- createWorkbook()

addWorksheet(wb, "Overlap_Counts")
writeData(
  wb,
  "Overlap_Counts",
  as.data.frame(overlap_mat),
  rowNames = TRUE
)

addWorksheet(wb, "Fisher_Pvalues")
writeData(
  wb,
  "Fisher_Pvalues",
  as.data.frame(pval_mat),
  rowNames = TRUE
)

saveWorkbook(
  wb,
  "ER_CHD_overlap_analysis.xlsx",
  overwrite = TRUE
)