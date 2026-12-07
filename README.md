# Functional Genomics Workflow

Computational analysis of transcriptional regulation in ER-positive breast cancer through the integration of multiple functional genomics datasets.

## Project Overview

This repository contains computational workflows developed during an MSc Bioinformatics and Systems Biology research project at the University of Manchester.

The research investigated the regulatory roles of CHD3 and CHD4, components of the NuRD chromatin remodelling complex, through the integration of chromatin accessibility, transcription factor binding, histone modification and gene expression datasets.

## Functional Genomics Technologies

| Technology | Application |

| --- | --- |

| RNA-seq | Differential gene expression |

| ATAC-seq | Chromatin accessibility |

| ChIP-seq | Protein-DNA interactions |

| H3K27ac ChIP-seq | Identification of active regulatory regions |

| KAS-seq | Profiling of transcription-associated single-stranded DNA |

## Computational Workflow

### 1. Peak-Gene Enrichment Analysis

- Integration of genomic peak sets and differentially expressed gene sets using PEGS.

- Investigation of peak-gene associations across genomic distances ranging from 150 bp to 2 Mb.

- Incorporation of topologically associating domains (TADs) into enrichment analyses.

- Automation of enrichment analyses using Bash.

### 2. Peak-Gene Correlation Analysis

- Integration of differential peak analysis and RNA-seq results.

- Genomic peak annotation using ChIPseeker.

- Pearson correlation analysis of peak and gene expression log2 fold changes.

- Generation of scatter plots and density visualisations.

- Parameterised analysis of CHD3, CHD4 and combined CHD3/CHD4 experimental conditions.

### 3. Gene Set Overlap Analysis

- Comparison of ER-associated and CHD-associated gene sets.

- Quantification of gene overlaps.

- Statistical assessment using Fisher's exact tests.

### 4. Motif Analysis Preparation

- Genomic interval manipulation using GenomicRanges.

- Transcription start site assignment.

- Classification of peak-gene distances.

- Preparation of genomic peak sets for downstream motif analysis.

### 5. Data Visualisation

- Multi-omics peak-gene enrichment heatmaps.

- TAD-based enrichment visualisation.

- Peak-gene correlation plots.

- Publication-oriented figure generation.

- Reusable and parameterised plotting functions.

## Technical Skills and Tools

| Category | Tools and Methods |

| --- | --- |

| Programming | R, Bash |

| Bioinformatics | PEGS, DiffBind, Galaxy, ChIPseeker |

| Genomic Analysis | GenomicRanges, genomic interval analysis, genomic annotation |

| Statistical Analysis | Pearson correlation, Fisher's exact test |

| Data Manipulation | dplyr, tidyr, stringr |

| Data Visualisation | ggplot2, heatmaps, scatter plots, density plots |

| Computing | Linux, HPC, Conda |

| Dependency Management | renv |

| Version Control | Git, GitHub |

## Repository Structure

| Directory | Description |

| --- | --- |

| [01_pegs_analysis](01_pegs_analysis/) | Automated peak-gene enrichment analysis |

| [02_peak_gene_correlation](02_peak_gene_correlation/) | Parameterised peak-gene correlation workflows |

| [03_gene_set_overlap](03_gene_set_overlap/) | Gene overlap and statistical analysis |

| [04_motif_analysis](04_motif_analysis/) | Genomic peak preparation for motif analysis |

| [05_visualisation](05_visualisation/) | Enrichment heatmaps and publication-oriented visualisations |

| [docs](docs/) | Input data requirements and documentation |

| [exploratory](exploratory/) | Preliminary computational analyses |

| [archive](archive/) | Original research scripts retained for reference |

## Reference Genome

GRCh38 (hg38)

## Code Organisation and Reproducibility

The original research scripts have been reorganised and refactored to improve readability, modularity and maintainability.

The repository incorporates:

- Reusable and parameterised R functions.

- Structured input and output directories.

- Relative file paths.

- Input file validation.

- Automated analysis and visualisation workflows.

- R package dependency management using renv.

- Documented input data requirements.

Further information regarding required file formats and directory structure is available in the [input data documentation](docs/input_data.md).

## Data Availability and Workflow Status

The original research datasets and results are not included in this repository.

This repository serves as a portfolio of computational methods developed during the research project. The refactored scripts and software environment have not been fully revalidated against the original research datasets.


