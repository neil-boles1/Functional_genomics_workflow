# Activate pegs
conda activate pegs

# Run pegs at various distances, keeping intersection bed files (-k parameter)

pegs hg38 \
  --peaks ./InputPeaks/*.bed4 \
  --genes ./Clusters/*.txt \
  -d 150 300 500 700 1000 5000 10000 50000 100000 200000 500000 1000000 1500000 2000000 \
  -o ./pegs_output_with_intersections \
  -k

# w/ tad file 
pegs hg38 \
  --peaks ./InputPeaks/*.bed4 \
  --genes ./Clusters/*.txt \
  -d 150 300 500 700 1000 5000 10000 50000 100000 200000 500000 1000000 1500000 2000000  \
  -o ./pegs_output_with_intersections_and_tads \
  -t ./tad_file/ENCFF164AGX_tads_unique.bed \
  -k

# pegs help
pegs --help