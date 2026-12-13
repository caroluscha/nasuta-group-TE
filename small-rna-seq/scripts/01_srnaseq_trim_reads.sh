#!/bin/bash
# Trim small RNA reads (Trim Galore)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/trim_reads.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=trim
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

#trim_galore --illumina --paired reads/DBCC049*_R*_001.fastq.gz
ls ../processed/reads/DBCC052*_R1_001.fastq.gz \
    | awk -F "_R1_001.fastq.gz" '{print $1}' \
    | sort -u \
    | parallel "trim_galore --paired {}_R1_001.fastq.gz {}_R2_001.fastq.gz"
