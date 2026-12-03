\# Functional Genomics Workflow



\## Project Overview



Computational workflows developed during an MSc Bioinformatics

and Systems Biology research project at the University of

Manchester, investigating transcriptional regulation in

ER-positive breast cancer.



The project focuses on the CHD3 and CHD4 components of the

NuRD chromatin remodelling complex through the integration

of multiple functional genomics datasets.



\## Data Types



\- RNA-seq

\- ATAC-seq

\- ChIP-seq

\- H3K27ac ChIP-seq

\- KAS-seq



\## Computational Workflow



\### 1. Peak-Gene Enrichment Analysis



Integration of genomic peak sets and differentially expressed

gene sets using PEGS across genomic distances ranging from

150 bp to 2 Mb, including analyses incorporating topologically

associating domains (TADs).



\### 2. Peak-Gene Correlation Analysis



Integration of differential peak and gene expression results,

genomic annotation using ChIPseeker, and Pearson correlation

analysis of log2 fold changes.



\### 3. Gene Set Overlap Analysis



Comparison of ER-associated and CHD-associated gene sets

using overlap analysis and Fisher's exact tests.



\### 4. Motif Analysis Preparation



Genomic peak annotation, transcription start site assignment

and preparation of peak-gene tables for downstream motif analysis.



\### 5. Data Visualisation



Generation of enrichment heatmaps, correlation plots and

publication-oriented figures.



\## Software and Tools



\- R

\- Bash

\- PEGS

\- DiffBind

\- Galaxy

\- Conda

\- ChIPseeker

\- GenomicRanges

\- ggplot2



\## Reference Genome



GRCh38 (hg38)



\## Repository Structure



| Directory | Description |

| --- | --- |

| 01\_pegs\_analysis | Peak-gene enrichment analysis |

| 02\_peak\_gene\_correlation | Peak and gene expression correlations |

| 03\_gene\_set\_overlap | Gene overlap and statistical testing |

| 04\_motif\_analysis | Preparation for motif analysis |

| 05\_visualisation | Heatmaps and other visualisations |

| exploratory | Preliminary analyses |



\## Data Availability



The original research datasets and results are not included

in this repository.



The scripts document the computational approaches developed

during the research project. Reproduction of the original

analyses requires access to the corresponding input datasets.



\## Input Data Requirements



See the \[input data documentation](docs/input\_data.md)

for required file formats, genomic annotations and

directory structure.



