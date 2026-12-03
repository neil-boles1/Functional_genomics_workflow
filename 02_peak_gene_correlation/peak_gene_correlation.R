# ============================================================
# Reusable PEGS peak-gene correlation analysis
# ============================================================

library(ChIPseeker)
library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(ggplot2)

run_peak_gene_correlation <- function(
    galaxy_file,
    diffbind_file,
    rna_file,
    output_prefix,
    plot_type = "scatter"
) {
  
  # ----------------------------------------------------------
  # 1. Validate inputs
  # ----------------------------------------------------------
  
  plot_type <- match.arg(
    plot_type,
    c("scatter", "density")
  )
  
  input_files <- c(
    galaxy_file,
    diffbind_file,
    rna_file
  )
  
  missing_files <- input_files[!file.exists(input_files)]
  
  if (length(missing_files) > 0) {
    stop(
      "Missing input files: ",
      paste(missing_files, collapse = ", ")
    )
  }
  
  dir.create(
    dirname(output_prefix),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # ----------------------------------------------------------
  # 2. Read Galaxy PEGS output
  # ----------------------------------------------------------
  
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
  
  cat("Rows before deduplication:", nrow(joined), "\n")
  
  joined <- unique(joined)
  
  cat("Rows after deduplication:", nrow(joined), "\n")
  
  joined <- joined[, c(
    "chr_peak",
    "start_peak",
    "end_peak",
    "peak_id",
    "peak_log2FC",
    "peak_padj",
    "gene_name"
  )]
  
  # ----------------------------------------------------------
  # 3. Read RNA-seq results
  # ----------------------------------------------------------
  
  rna <- read.delim(rna_file)
  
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
  
  # ----------------------------------------------------------
  # 4. Merge PEGS assignments with RNA-seq results
  # ----------------------------------------------------------
  
  final <- merge(
    joined,
    rna,
    by = "gene_name"
  )
  
  cat("Rows after RNA merge:", nrow(final), "\n")
  
  # ----------------------------------------------------------
  # 5. Read and annotate original DiffBind peaks
  # ----------------------------------------------------------
  
  diffbind <- read.delim(diffbind_file)
  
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
  
  anno_df <- as.data.frame(peakAnno)
  
  # ----------------------------------------------------------
  # 6. Build annotation table
  # ----------------------------------------------------------
  
  annotation_table <- data.frame(
    peak_id = diffbind$id,
    annotation = anno_df$annotation,
    distanceToTSS = anno_df$distanceToTSS
  )
  
  final <- merge(
    final,
    annotation_table,
    by = "peak_id"
  )
  
  print(
    table(
      sub("\\s*\\(.*", "", final$annotation)
    )
  )
  
  # ----------------------------------------------------------
  # 7. Simplify annotations
  # ----------------------------------------------------------
  
  final$category <- "Enhancer"
  
  final$category[
    grepl("Promoter", final$annotation)
  ] <- "Promoter"
  
  final$category[
    grepl("Intron", final$annotation)
  ] <- "Intron"
  
  cat("\nPeak categories:\n")
  
  print(table(final$category))
  
  # ----------------------------------------------------------
  # 8. Pearson correlation
  # ----------------------------------------------------------
  
  cor_test <- cor.test(
    final$peak_log2FC,
    final$RNA_log2FC,
    method = "pearson"
  )
  
  r <- round(cor_test$estimate, 3)
  
  pval <- signif(cor_test$p.value, 3)
  
  cat("\nCorrelation coefficient:", r, "\n")
  cat("P-value:", pval, "\n")
  
  # ----------------------------------------------------------
  # 9. Generate plots
  # ----------------------------------------------------------
  
  plot_title <- paste0(
    "Peak-RNA Correlation\nr = ",
    r,
    ", p = ",
    pval
  )
  
  if (plot_type == "scatter") {
    
    p <- ggplot(
      final,
      aes(
        x = peak_log2FC,
        y = RNA_log2FC,
        colour = category
      )
    ) +
      geom_point(alpha = 0.5) +
      geom_smooth(
        method = "lm",
        colour = "black",
        se = TRUE
      ) +
      geom_vline(xintercept = 0) +
      geom_hline(yintercept = 0) +
      theme_classic() +
      labs(
        title = plot_title,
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
    
  } else {
    
    p <- ggplot(
      final,
      aes(
        x = peak_log2FC,
        y = RNA_log2FC
      )
    ) +
      stat_density_2d(
        aes(fill = after_stat(level)),
        geom = "polygon",
        contour = TRUE
      ) +
      scale_fill_viridis_c(name = "Density") +
      geom_smooth(
        method = "lm",
        colour = "black",
        linewidth = 1,
        se = TRUE
      ) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed"
      ) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed"
      ) +
      theme_classic() +
      labs(
        title = plot_title,
        x = "Peak log2FC",
        y = "RNA log2FC"
      ) +
      theme(
        plot.title = element_text(hjust = 0.5)
      )
    
  }
  
  print(p)
  
  # ----------------------------------------------------------
  # 10. Save outputs
  # ----------------------------------------------------------
  
  ggsave(
    paste0(output_prefix, ".pdf"),
    plot = p,
    width = 8,
    height = 6
  )
  
  saveRDS(
    final,
    paste0(output_prefix, ".rds")
  )
  
  write.table(
    final,
    file = paste0(output_prefix, ".tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  cat("\nAnalysis complete:", output_prefix, "\n")
  
  invisible(
    list(
      data = final,
      correlation = cor_test,
      plot = p
    )
  )
  
}