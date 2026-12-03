# ============================================================
# PEGS peak-gene correlation analysis
# ============================================================

library(ChIPseeker)
library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(ggplot2)

# ============================================================
# Input files
# ============================================================

galaxy_file <- "join_3_50kb.interval"

diffbind_file <- "sichd3-vs-sicont.diffbind.xls"

rna_file <- "CHD3_SIRNA__vs__CONTROL_SIRNA.xls"

# ============================================================
# Validate input files
# ============================================================

input_files <- c(galaxy_file, diffbind_file, rna_file)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing input files: ",
    paste(missing_files, collapse = ", ")
  )
}

# ============================================================
# Read Galaxy PEGS output
# ============================================================

joined <- read.delim(
  galaxy_file,
  header = FALSE
)

colnames(joined) <- c(
  "chr_tss",
  "start_tss",
  "end_tss",
  "gene_name",
  "chr_peak",
  "start_peak",
  "end_peak",
  "peak_id",
  "mean_intensity",
  "strand",
  "peak_log2FC",
  "peak_padj"
)

cat(
  "Rows before deduplication:",
  nrow(joined),
  "\n"
)

joined <- unique(joined)

cat(
  "Rows after deduplication:",
  nrow(joined),
  "\n"
)

joined <- joined[, c(
  "chr_peak",
  "start_peak",
  "end_peak",
  "peak_id",
  "peak_log2FC",
  "peak_padj",
  "gene_name"
)]

# ============================================================
# Read RNA-seq results
# ============================================================

rna <- read.delim(
  rna_file
)

rna <- rna[, c(
  "gene_name",
  "log2FoldChange",
  "padj"
)]

colnames(rna) <- c(
  "gene_name",
  "RNA_log2FC",
  "RNA_padj"
)

# ============================================================
# Merge PEGS assignments with RNA
# ============================================================

length(
  intersect(
    unique(joined$gene_name),
    unique(rna$gene_name)
  )
)

final <- merge(
  joined,
  rna,
  by = "gene_name"
)

cat(
  "Annotated rows:",
  nrow(final),
  "\n"
)

table(
  sub("\\s*\\(.*", "", final$annotation)
)

cat(
  "Rows after RNA merge:",
  nrow(final),
  "\n"
)

# ============================================================
# Read ORIGINAL DiffBind peaks
# ============================================================

diffbind <- read.delim(
  diffbind_file
)

# ============================================================
# Annotate ORIGINAL peaks
# ============================================================

peaks <- GRanges(
  seqnames = diffbind$chr,
  ranges = IRanges(
    start = diffbind$start,
    end = diffbind$stop
  )
)

peakAnno <- annotatePeak(
  peaks,
  TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene,
  annoDb = "org.Hs.eg.db",
  tssRegion = c(-2000, 2000)
)

anno_df <- as.data.frame(
  peakAnno
)

# ============================================================
# Build annotation table
# ============================================================

annotation_table <- data.frame(
  peak_id = diffbind$id,
  annotation = anno_df$annotation,
  distanceToTSS = anno_df$distanceToTSS
)

# ============================================================
# Add annotations
# ============================================================

final <- merge(
  final,
  annotation_table,
  by = "peak_id"
)

# ============================================================
# Simplify annotations
# ============================================================

final$category <- "Enhancer"

final$category[
  grepl(
    "Promoter",
    final$annotation
  )
] <- "Promoter"

final$category[
  grepl(
    "Intron",
    final$annotation
  )
] <- "Intron"

cat("\nPeak categories:\n")

print(
  table(
    final$category
  )
)

# ============================================================
# Correlation
# ============================================================

cor_test <- cor.test(
  final$peak_log2FC,
  final$RNA_log2FC,
  method = "pearson"
)

r <- round(
  cor_test$estimate,
  3
)

pval <- signif(
  cor_test$p.value,
  3
)

cat(
  "\nCorrelation coefficient:",
  r,
  "\n"
)

cat(
  "P-value:",
  pval,
  "\n"
)

# ============================================================
# Plot
# ============================================================

p <- ggplot(
  final,
  aes(
    x = peak_log2FC,
    y = RNA_log2FC,
    colour = category
  )
) +
  
  geom_point(
    alpha = 0.5
  ) +
  
  geom_smooth(
    method = "lm",
    colour = "black",
    se = TRUE
  ) +
  
  geom_vline(
    xintercept = 0
  ) +
  
  geom_hline(
    yintercept = 0
  ) +
  
  theme_classic() +
  
  labs(
    title = paste0(
      "Peak-RNA Correlation\nr = ",
      r,
      ", p = ",
      pval
    ),
    x = "Peak log2FC",
    y = "RNA log2FC"
  ) +
  
  scale_colour_manual(
    values = c(
      Promoter = "red",
      Intron = "blue",
      Enhancer = "darkgreen"
    )
  )

print(p)

# ============================================================
# Save outputs
# ============================================================

ggsave(
  "PEGS_correlation_annotated_3.pdf",
  plot = p,
  width = 8,
  height = 6
)

saveRDS(
  final,
  "PEGS_correlation_annotated_3.rds"
)

write.table(
  final,
  file = "PEGS_correlation_annotated_3.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat(
  "\nAnalysis complete.\n"
)