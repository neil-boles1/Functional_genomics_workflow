# ============================================================
# PEGS heatmap:
# - reads p-values from "P values"
# - reads overlap information from "Common Genes"
# - colours only significant cells (p <= 0.05)
# - generates labelled and unlabelled heatmaps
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

if (!file.exists(results_file)) {
  stop("PEGS results file not found: ", results_file)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 2. Read PEGS sheets
# ----------------------------

pvals <- read_excel(
  results_file,
  sheet = "P values"
)

common_genes <- read_excel(
  results_file,
  sheet = "Common Genes"
)

# ----------------------------
# 3. Store the original peak-set
#    order from the Excel sheet
# ----------------------------

peak_order <- unique(pvals$`Peak set`)

# ----------------------------
# 4. Convert both sheets from
#    wide format to long format
# ----------------------------

pvals_long <- pvals %>%
  pivot_longer(
    cols = -c(`Peak set`, Interval),
    names_to = "Gene_set",
    values_to = "pvalue"
  )

common_long <- common_genes %>%
  pivot_longer(
    cols = -c(`Peak set`, Interval),
    names_to = "Gene_set",
    values_to = "overlap"
  )

# ----------------------------
# 5. Convert overlap entries
#    into overlap counts
# ----------------------------

# This handles:
# - cells already containing a number, such as 12
# - cells containing gene lists separated by commas or semicolons
# - blank or NA cells

common_long <- common_long %>%
  mutate(
    overlap_text = trimws(as.character(overlap)),
    
    overlap_count = case_when(
      is.na(overlap) ~ 0L,
      overlap_text == "" ~ 0L,
      
      # If the cell already contains a number, retain it
      grepl("^[0-9]+$", overlap_text) ~ as.integer(overlap_text),
      
      # Otherwise, count comma- or semicolon-separated genes
      TRUE ~ str_count(overlap_text, "[,;]") + 1L
    )
  )

# ----------------------------
# 6. Join p-values with overlap
#    counts
# ----------------------------

plot_data <- pvals_long %>%
  left_join(
    common_long %>%
      select(
        `Peak set`,
        Interval,
        Gene_set,
        overlap_count
      ),
    by = c(
      "Peak set",
      "Interval",
      "Gene_set"
    )
  )

# ----------------------------
# 7. Process p-values and
#    interval labels
# ----------------------------

plot_data <- plot_data %>%
  mutate(
    pvalue = as.numeric(pvalue),
    
    # Colour only significant results
    logp_sig = ifelse(
      !is.na(pvalue) & pvalue <= 0.05,
      -log10(pvalue),
      NA_real_
    ),
    
    # ggplot places the first factor level at the bottom.
    # These levels therefore display from 150 bp at the top
    # to 2 Mb at the bottom.
    Interval_label = factor(
      Interval,
      levels = c(
        2000000,
        1500000,
        1000000,
        500000,
        200000,
        100000,
        50000,
        10000,
        5000,
        1000,
        700,
        500,
        300,
        150
      ),
      labels = c(
        "2 Mb",
        "1.5 Mb",
        "1 Mb",
        "500 kb",
        "200 kb",
        "100 kb",
        "50 kb",
        "10 kb",
        "5 kb",
        "1 kb",
        "700 bp",
        "500 bp",
        "300 bp",
        "150 bp"
      )
    )
  )

# ----------------------------
# 8. Create one continuous
#    y-axis for both peak sets
# ----------------------------

interval_levels <- levels(plot_data$Interval_label)

# ggplot draws the first factor levels at the bottom.
# Therefore, reverse only the peak-set order when constructing
# the factor levels. This places the first Excel peak set at the top,
# while preserving 150 bp to 2 Mb within each peak set.

combined_levels <- unlist(
  lapply(
    rev(peak_order),
    function(peak_name) {
      paste(
        peak_name,
        interval_levels,
        sep = "___"
      )
    }
  )
)

plot_data <- plot_data %>%
  mutate(
    Peak_interval = factor(
      paste(
        `Peak set`,
        Interval_label,
        sep = "___"
      ),
      levels = combined_levels
    )
  )

plot_data <- plot_data %>%
  mutate(
    Technology = case_when(
      
      `Peak set` %in% c(
        "hsi3_4_GC.bed4",
        "hsi3_4_LC.bed4",
        "hsi4_GC.bed4",
        "hsi4_LC.bed4"
      ) ~ "Acetylation_ChIP",
      
      str_starts(`Peak set`, "foxa1_") ~ "foxa1_ChIP_seq",
      str_starts(`Peak set`, "er_") ~ "er_ChIP_seq",
      
      `Peak set` %in% c(
        "3_C.bed4",
        "4_C.bed4") ~ "ChIP_seq_normal",
      
      `Peak set` %in% c(
        "si4_GA.bed4",
        "si4_LA.bed4"
      ) ~ "ATAC_seq",
      
      `Peak set` %in% c(
        "si3+4-vs-C_GK.bed4",
        "si3+4-vs-C_LK.bed4"
      ) ~ "KAS_seq",
      
      TRUE ~ "Other"
    )
  )

# ----------------------------
# 9. Determine colour-scale
#    maximum safely
# ----------------------------

make_heatmap <- function(df, outfile, width = 7, height = 5,
                         show_labels = TRUE) {
  
  max_val <- max(df$logp_sig, na.rm = TRUE)
  
  if(!is.finite(max_val) || max_val <= 1.30103){
    max_val <- 1.301031
  }
  
  peak_block_labels <- df %>%
    group_by(`Peak set`) %>%
    summarise(
      Peak_interval = levels(Peak_interval)[
        match(
          paste(first(`Peak set`), "150 bp", sep = "___"),
          levels(Peak_interval)
        )
      ],
      .groups = "drop"
    )
  
  p <- ggplot(
    df,
    aes(
      x = Gene_set,
      y = Peak_interval,
      fill = logp_sig
    )
  ) +
    
    geom_tile(
      colour = "grey80",
      linewidth = 0.25
    ) +
    
    scale_y_discrete(
      position = "right",
      labels = function(x){
        sub("^.*___", "", x)
      }
    ) +
    
    scale_fill_gradient(
      low = "white",
      high = "red",
      na.value = "white",
      limits = c(1.30103, max_val),
      name = expression(-logp)
    ) +
    
    coord_cartesian(clip = "off") +
    
    theme_minimal() +
    
    theme(
      panel.grid = element_blank(),
      
      plot.margin = margin(
        5.5,
        5.5,
        5.5,
        80
      ),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      
      axis.text.y.right = element_text(
        size = 7
      )
    )
  
  # Add both text layers only for the labelled version.
  if (show_labels) {
    p <- p +
      geom_text(
        data = subset(df, !is.na(logp_sig)),
        aes(label = overlap_count),
        colour = "black",
        size = 2.5
      ) +
      geom_text(
        data = peak_block_labels,
        aes(x = -0.3, y = Peak_interval, label = `Peak set`),
        inherit.aes = FALSE,
        fontface = "bold",
        hjust = 1,
        size = 2.25
      )
  }
  
  ggsave(
    outfile,
    p,
    width = width,
    height = height,
    device = "pdf"
  )
  
}

# ----------------------------
# 10. Create heatmap
# ----------------------------

plot_specs <- tibble::tribble(
  ~Technology,        ~height,
  "Acetylation_ChIP", 7,
  "foxa1_ChIP_seq",   7,
  "er_ChIP_seq",      7,
  "ChIP_seq_normal",  5,
  "ATAC_seq",         5,
  "KAS_seq",          5
)

for (i in seq_len(nrow(plot_specs))) {
  tech <- plot_specs$Technology[i]
  h <- plot_specs$height[i]
  w <- 7
  
  df <- subset(plot_data, Technology == tech)
  
  if (nrow(df) == 0L) {
    warning("No data for technology: ", tech)
    next
  }
  
  for (show_labels in c(TRUE, FALSE)) {
    suffix <- if (show_labels) "labelled" else "unlabelled"
    
    outfile <- file.path(
      output_dir,
      sprintf("PEGS_%s_h%dw%d_%s.pdf", tech, h, w, suffix)
    )
    
    make_heatmap(
      df,
      outfile = outfile,
      width = w,
      height = h,
      show_labels = show_labels
    )
  }
}
