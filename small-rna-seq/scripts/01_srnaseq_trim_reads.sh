#!/bin/bash
#SBATCH --job-name=trim_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

# Trim small RNA reads with Trim Galore (adapters auto-detected). Only read 1 is trimmed and used downstream
# Output: ../processed/trimmed_reads/<library>_R1_001_trimmed.fq.gz
# Trims every library in raw_reads (both batches: DBCC047 and DBCC052; see reference/metadata/srnaseq_metadata.tsv)
# DBCC052 was sequenced paired-end only for faster turnaround; read 2 is not used for small RNA

# 1. Define input and output directories (Relative paths from small-rna-seq/scripts/)
INPUT_DIR="../data/raw_reads"
OUTPUT_DIR="../processed/trimmed_reads"

mkdir -p $OUTPUT_DIR

echo "Starting Trim Galore on reads in $INPUT_DIR..."

# 2. Trim read 1 of each library in parallel (Change the fastq ending to match read file names)
find $INPUT_DIR -maxdepth 1 -type f -name "*_R1_001.fastq.gz" \
    | sort -u \
    | parallel --halt soon,fail=1 --line-buffer --jobs 24 \
        "trim_galore -o $OUTPUT_DIR {}"

echo "Trimming complete! Trimmed files are located in $OUTPUT_DIR."
