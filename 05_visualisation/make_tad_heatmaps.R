# ============================================================
# TAD heatmap
# ============================================================

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(stringr)

# ----------------------------
# 1. File paths
# ----------------------------

results_file <- file.path("data", "pegs", "pegs_results.xlsx")
output_dir <- file.path("results", "heatmaps")
if (!file.exists(results_file)) stop("Missing workbook: ", results_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 2. Read sheets
# ----------------------------

pvals <- read_excel(
  results_file,
  sheet = "P values (TADs)"
)

common_genes <- read_excel(
  results_file,
  sheet = "Common Genes (TADs)"
)

# ----------------------------
# 3. Correct cluster assignment
# ----------------------------

colnames(pvals) <- c(
  "Peak set",
  "siCHD3+4_DR",
  "siCHD3+4_UR",
  "siCHD3_DR",
  "siCHD4_DR",
  "siCHD3_UR",
  "siCHD4_UR"
)

colnames(common_genes) <- c(
  "Peak set",
  "siCHD3+4_DR",
  "siCHD3+4_UR",
  "siCHD3_DR",
  "siCHD4_DR",
  "siCHD3_UR",
  "siCHD4_UR"
)

# ----------------------------
# 4. Convert to long format
# ----------------------------

pvals_long <- pvals %>%
  pivot_longer(
    cols = -`Peak set`,
    names_to = "Gene_set",
    values_to = "pvalue"
  )

common_long <- common_genes %>%
  pivot_longer(
    cols = -`Peak set`,
    names_to = "Gene_set",
    values_to = "overlap"
  )

# ----------------------------
# 5. Count overlaps
# ----------------------------

common_long <- common_long %>%
  mutate(
    overlap_text = trimws(
      as.character(overlap)
    ),
    
    overlap_count = case_when(
      is.na(overlap) ~ 0L,
      overlap_text == "" ~ 0L,
      
      grepl(
        "^[0-9]+$",
        overlap_text
      ) ~ as.integer(overlap_text),
      
      TRUE ~ str_count(
        overlap_text,
        "[,;]"
      ) + 1L
    )
  )

# ----------------------------
# 6. Join datasets
# ----------------------------

plot_data <- pvals_long %>%
  left_join(
    common_long %>%
      select(
        `Peak set`,
        Gene_set,
        overlap_count
      ),
    by = c(
      "Peak set",
      "Gene_set"
    )
  )

# ----------------------------
# 7. Remove .bed4 suffix
# ----------------------------

plot_data$`Peak set` <- gsub(
  "\\.bed4$",
  "",
  as.character(plot_data$`Peak set`)
)

# ----------------------------
# 8. Peak ordering
# ----------------------------

peak_levels <- c(
  
  "3_C",
  "4_C",
  
  "si3+4-vs-C_GK",
  "si3+4-vs-C_LK",
  
  "hsi3_4_GC",
  "hsi3_4_LC",
  
  "hsi4_GC",
  "hsi4_LC",
  
  "si4_GA",
  "si4_LA",
  
  "foxa1_e2_sichd3+4_GC",
  "foxa1_e2_sichd3+4_LC",
  
  "foxa1_e2_sichd4_GC",
  "foxa1_e2_sichd4_LC",
  
  "er_e2_sichd3+4_GC",
  "er_e2_sichd3+4_LC",
  
  "er_e2_sichd4_GC",
  "er_e2_sichd4_LC"
)

# ----------------------------
# 9. Pretty labels
# ----------------------------

peak_labels <- c(
  
  "3_C" = "CHD3 ChIP",
  
  "4_C" = "CHD4 ChIP",
  
  "si3+4-vs-C_GK" = "KAS-seq siCHD3+4 gain",
  "si3+4-vs-C_LK" = "KAS-seq siCHD3+4 loss",
  
  "hsi3_4_GC" = "H3K27ac siCHD3+4 gain",
  "hsi3_4_LC" = "H3K27ac siCHD3+4 loss",
  
  "hsi4_GC" = "H3K27ac siCHD4 gain",
  "hsi4_LC" = "H3K27ac siCHD4 loss",
  
  "si4_GA" = "ATAC-seq siCHD4 gain",
  "si4_LA" = "ATAC-seq siCHD4 loss",
  
  "foxa1_e2_sichd3+4_GC" = "FOXA1 siCHD3+4 gain",
  "foxa1_e2_sichd3+4_LC" = "FOXA1 siCHD3+4 loss",
  
  "foxa1_e2_sichd4_GC" = "FOXA1 siCHD4 gain",
  "foxa1_e2_sichd4_LC" = "FOXA1 siCHD4 loss",
  
  "er_e2_sichd3+4_GC" = "ER siCHD3+4 gain",
  "er_e2_sichd3+4_LC" = "ER siCHD3+4 loss",
  
  "er_e2_sichd4_GC" = "ER siCHD4 gain",
  "er_e2_sichd4_LC" = "ER siCHD4 loss"
)

# ----------------------------
# 10. Process p-values
# ----------------------------

plot_data <- plot_data %>%
  mutate(
    
    pvalue = as.numeric(
      pvalue
    ),
    
    logp_sig = ifelse(
      !is.na(pvalue) &
        pvalue <= 0.05,
      -log10(pvalue),
      NA_real_
    ),
    
    Gene_set = factor(
      Gene_set,
      levels = c(
        "siCHD3_DR",
        "siCHD3_UR",
        "siCHD3+4_DR",
        "siCHD3+4_UR",
        "siCHD4_DR",
        "siCHD4_UR"
      )
    ),
    
    `Peak set` = factor(
      `Peak set`,
      levels = rev(peak_levels)
    )
  )

# ----------------------------
# 11. Heatmap function
# ----------------------------

make_heatmap <- function(df, outfile, publication = FALSE) {
  max_val <- max(df$logp_sig, na.rm = TRUE)
  if (!is.finite(max_val) || max_val <= 1.30103) max_val <- 1.301031
  
  p <- ggplot(df, aes(x = Gene_set, y = `Peak set`, fill = logp_sig)) +
    geom_tile(colour = if (publication) "grey85" else "grey80",
              linewidth = if (publication) 0.20 else 0.25)
  
  if (!publication) {
    p <- p + geom_text(data = subset(df, !is.na(logp_sig)),
                       aes(label = overlap_count), size = 3)
  }
  
  p <- p + scale_fill_gradient(low = "white", high = "red",
                               na.value = "white", limits = c(1.30103, max_val),
                               name = expression(-log[p])) +
    scale_y_discrete(labels = peak_labels) + theme_minimal()
  
  if (publication) {
    p <- p + theme(panel.grid = element_blank(), axis.title = element_blank(),
                   axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11, colour = "black"),
                   axis.text.y = element_text(size = 10, colour = "black"),
                   axis.ticks = element_blank(), legend.title = element_text(size = 11),
                   legend.text = element_text(size = 10))
  } else {
    p <- p + theme(panel.grid = element_blank(),
                   axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
                   axis.text.y = element_text(size = 9)) + labs(x = "RNA-seq Clusters", y = NULL)
  }
  ggsave(outfile, p, width = if (publication) 8.5 else 9, height = 6.5, device = "pdf")
}

make_heatmap(plot_data, file.path(output_dir, "TAD_heatmap.pdf"))
make_heatmap(plot_data, file.path(output_dir, "TAD_heatmap_publication.pdf"), publication = TRUE)
cat("Finished. Outputs: ", output_dir, "\n", sep = "")
