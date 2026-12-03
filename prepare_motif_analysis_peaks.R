# Peaks for motif analysis ---------------------------------

library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(AnnotationDbi)

# ------------------------------
# Generate gene annotation
# ------------------------------

genes <- genes(TxDb.Hsapiens.UCSC.hg38.knownGene)

gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = names(genes),
  keytype = "ENTREZID",
  column = "SYMBOL",
  multiVals = "first"
)

mcols(genes)$symbol <- gene_symbols

genes <- genes[!is.na(mcols(genes)$symbol)]

tss <- resize(
  genes,
  width = 1,
  fix = "start"
)

# ------------------------------
# PEGS distance bins
# ------------------------------

pegs_breaks <- c(
  0,
  150,
  300,
  500,
  700,
  1000,
  5000,
  10000,
  50000,
  100000,
  200000,
  500000,
  1000000,
  1500000,
  2000000
)

pegs_labels <- c(
  "<=150bp",
  "151-300bp",
  "301-500bp",
  "501-700bp",
  "701bp-1kb",
  "1-5kb",
  "5-10kb",
  "10-50kb",
  "50-100kb",
  "100-200kb",
  "200-500kb",
  "500kb-1Mb",
  "1-1.5Mb",
  "1.5-2Mb"
)

# ------------------------------
# Autodetect gene lists
# ------------------------------

gene_lists <- list.files(
  pattern = "2000000_(UP|DOWN)\\.txt$"
)

# ------------------------------
# Peak-file mapping
# ------------------------------

peak_lookup <- c(
  
  "CHD3_ChIP" = "3_C.bed4",
  "CHD4_ChIP" = "4_C.bed4",
  
  "H3K27ac_siCHD3+4_gain" = "hsi3_4_GC.bed4",
  "H3K27ac_siCHD3+4_loss" = "hsi3_4_LC.bed4",
  
  "H3K27ac_siCHD4_gain" = "hsi4_GC.bed4",
  "H3K27ac_siCHD4_loss" = "hsi4_LC.bed4",
  
  "ERalpha_siCHD3+4_gain" = "er_e2_sichd3+4_GC.bed4",
  "ERalpha_siCHD3+4_loss" = "er_e2_sichd3+4_LC.bed4",
  
  "ERalpha_siCHD4_gain" = "er_e2_sichd4_GC.bed4",
  "ERalpha_siCHD4_loss" = "er_e2_sichd4_LC.bed4",
  
  "FOXA1_siCHD3+4_gain" = "foxa1_e2_sichd3+4_GC.bed4",
  "FOXA1_siCHD3+4_loss" = "foxa1_e2_sichd3+4_LC.bed4",
  
  "FOXA1_siCHD4_gain" = "foxa1_e2_sichd4_GC.bed4",
  "FOXA1_siCHD4_loss" = "foxa1_e2_sichd4_LC.bed4",
  
  "KAS_siCHD3+4_gain" = "si3+4-vs-C_GK.bed4",
  "KAS_siCHD3+4_loss" = "si3+4-vs-C_LK.bed4",
  
  "ATAC_siCHD4_gain" = "si4_GA.bed4",
  "ATAC_siCHD4_loss" = "si4_LA.bed4"
)

# ------------------------------
# Output folder
# ------------------------------

dir.create(
  "Master_peak_gene_tables",
  showWarnings = FALSE
)

# ------------------------------
# Main loop
# ------------------------------

for(gene_file in gene_lists){
  
  cat("\nProcessing:", gene_file, "\n")
  
  peak_set <- sub(
    "\\.2000000_(UP|DOWN)\\.txt$",
    "",
    gene_file
  )
  
  peak_file <- peak_lookup[peak_set]
  
  if(is.na(peak_file)){
    cat("No peak mapping found\n")
    next
  }
  
  genes_of_interest <- unique(
    scan(
      gene_file,
      what = character(),
      quiet = TRUE
    )
  )
  
  peak_df <- read.delim(
    file.path(
      "InputPeaks",
      peak_file
    ),
    header = FALSE
  )
  
  peaks <- GRanges(
    seqnames = peak_df[,1],
    ranges = IRanges(
      start = peak_df[,2],
      end   = peak_df[,3]
    )
  )
  
  nearest_idx <- nearest(
    peaks,
    tss
  )
  
  assigned_gene <- mcols(tss)$symbol[
    nearest_idx
  ]
  
  keep <- assigned_gene %in%
    genes_of_interest
  
  peaks_keep <- peaks[keep]
  
  assigned_gene <- assigned_gene[keep]
  
  nearest_tss <- tss[
    nearest_idx[keep]
  ]
  
  # EDGE DISTANCE (more PEGS-like)
  
  distance_to_tss <- pmin(
    abs(
      start(peaks_keep) -
        start(nearest_tss)
    ),
    abs(
      end(peaks_keep) -
        start(nearest_tss)
    )
  )
  
  distance_bin <- cut(
    distance_to_tss,
    breaks = pegs_breaks,
    labels = pegs_labels,
    include.lowest = TRUE
  )
  
  master_table <- data.frame(
    
    gene = assigned_gene,
    
    chr = as.character(
      seqnames(peaks_keep)
    ),
    
    peak_start = start(peaks_keep),
    
    peak_end = end(peaks_keep),
    
    peak_width = width(peaks_keep),
    
    distance_to_tss = distance_to_tss,
    
    pegs_bin = distance_bin
  )
  
  master_table <- master_table[
    order(master_table$distance_to_tss),
  ]
  
  out_name <- sub(
    "\\.txt$",
    "_master.tsv",
    gene_file
  )
  
  write.table(
    master_table,
    file = file.path(
      "Master_peak_gene_tables",
      out_name
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  cat(
    nrow(master_table),
    "peaks retained\n"
  )
}

cat("\nFinished.\n")