# ============================================================
# Run peak-gene correlation analyses
# Execute from the repository root
# ============================================================

source(
  "02_peak_gene_correlation/peak_gene_correlation.R"
)

# ============================================================
# CHD3
# ============================================================

chd3_results <- run_peak_gene_correlation(
  
  galaxy_file = file.path(
    "data", "galaxy", "join_3_50kb.interval"
  ),
  
  diffbind_file = file.path(
    "data", "diffbind", "sichd3-vs-sicont.diffbind.xls"
  ),
  
  rna_file = file.path(
    "data", "rna_seq", "CHD3_SIRNA__vs__CONTROL_SIRNA.xls"
  ),
  
  output_prefix = file.path(
    "results", "correlations", "PEGS_correlation_annotated_3"
  ),
  
  plot_type = "scatter"
  
)

# ============================================================
# CHD3 and CHD4
# ============================================================

chd3_chd4_results <- run_peak_gene_correlation(
  
  galaxy_file = file.path(
    "data", "galaxy", "join_3_4_50kb.interval"
  ),
  
  diffbind_file = file.path(
    "data", "diffbind", "sichd3_4-vs-sicont.diffbind.xls"
  ),
  
  rna_file = file.path(
    "data", "rna_seq", "CHD3_CHD4_SIRNA__vs__CONTROL_SIRNA.xls"
  ),
  
  output_prefix = file.path(
    "results", "correlations", "PEGS_correlation_annotated_3_4"
  ),
  
  plot_type = "scatter"
  
)

# ============================================================
# CHD4
# ============================================================

chd4_results <- run_peak_gene_correlation(
  
  galaxy_file = file.path(
    "data", "galaxy", "join_4_50kb.interval"
  ),
  
  diffbind_file = file.path(
    "data", "diffbind", "sichd4-vs-sicont.diffbind.xls"
  ),
  
  rna_file = file.path(
    "data", "rna_seq", "CHD4_SIRNA__vs__CONTROL_SIRNA.xls"
  ),
  
  output_prefix = file.path(
    "results", "correlations", "PEGS_correlation_density_4"
  ),
  
  plot_type = "density"
  
)