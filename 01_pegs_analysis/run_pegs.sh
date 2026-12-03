#!/usr/bin/env bash

# Peak-gene enrichment analysis using PEGS
# Reference genome: GRCh38 (hg38)
# Run from the repository root.
# Activate the PEGS Conda environment before execution.

# Stop execution if a command fails
set -euo pipefail

# Create output directory
mkdir -p results/enrichment

# Define genomic distances in base pairs
distances=(
    150 300 500 700 1000
    5000 10000 50000 100000
    200000 500000 1000000
    1500000 2000000
)

# Standard PEGS analysis
pegs hg38 \
    --peaks data/peaks/*.bed4 \
    --genes data/gene_sets/*.txt \
    -d "${distances[@]}" \
    -o results/enrichment/pegs_standard \
    -k

# TAD-based PEGS analysis
pegs hg38 \
    --peaks data/peaks/*.bed4 \
    --genes data/gene_sets/*.txt \
    -d "${distances[@]}" \
    -o results/enrichment/pegs_tads \
    -t data/tads/ENCFF164AGX_tads_unique.bed \
    -k