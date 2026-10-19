joined <- read.delim(
  "galaxy_intersection.interval",
  header = FALSE
)

colnames(joined) <- c(
  "chr",
  "start",
  "end",
  "peak_id",
  "mean_intensity",
  "strand",
  "peak_log2FC",
  "peak_padj",
  "chr2",
  "start2",
  "end2",
  "gene_name"
)

joined <- joined[, c(
  "chr",
  "start",
  "end",
  "peak_id",
  "peak_log2FC",
  "peak_padj",
  "gene_name"
)]

head(joined)
tail(colnames(joined), 4)
str(joined)

rna <- read.delim(
  "./deseq2_files/CHD4_SIRNA__vs__CONTROL_SIRNA.xls"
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

nrow(final)

library(ggplot2)

ggplot(
  final,
  aes(
    x = peak_log2FC,
    y = RNA_log2FC
  )
) +
  geom_point(alpha = 0.4) +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = 0) +
  theme_classic()


