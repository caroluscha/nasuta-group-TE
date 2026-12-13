#!/bin/bash
# Convert BAMs to BED (bam2bed7) for read assignment
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/bam2bed7_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=bam2bed7
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

bam2bed7=../../scripts/helper_scripts/bam2bed7.sh

bam_dir=$(readlink -t ../processed/mapped)
readarray -t bam_files < <(find "$bam_dir" -maxdepth 1 -type f -name "*_ncRNAfiltered_mappedtodmel-all-chromosome-r6.sorted.bam")

for i in ${!bam_files[@]}
do
    bam_file=${bam_files[$i]}
    bed_file=${bam_file/sorted.bam/sorted.bed}

    echo ""
    echo "bam: $bam_file"
    echo "bed7: $bed_file"

    #$bam2bed7 -i "$bam_file" -o "$bed_file"
done

parallel -j 4 "$bam2bed7" -i {} -o {.}.bed ::: "${bam_files[@]}"