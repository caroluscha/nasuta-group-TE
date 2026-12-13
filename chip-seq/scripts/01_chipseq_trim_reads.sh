#!/bin/bash
#SBATCH --job-name=trim_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=72:00:00

# 1. Define input and output directories (Relative paths from chip-seq/scripts/)
INPUT_DIR="../data/raw_reads"
OUTPUT_DIR="../processed/trimmed_reads"

mkdir -p $OUTPUT_DIR

echo "Starting Trim Galore on reads in $INPUT_DIR..."

# 2. Process paired-end reads in parallel (Change the fastq ending to match read file names)
find $INPUT_DIR -maxdepth 1 -type f -name "*_R1_001.fastq.gz" \
    | awk -F "_R1_001.fastq.gz" '{print $1}' \
    | sort -u \
    | parallel --halt soon,fail=1 --line-buffer --jobs 24 \
        "trim_galore --illumina --paired -o $OUTPUT_DIR {}_R1_001.fastq.gz {}_R2_001.fastq.gz"

echo "Trimming complete! Trimmed files are located in $OUTPUT_DIR."
