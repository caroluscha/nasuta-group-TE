#!/bin/bash
#SBATCH --job-name=bam2bed_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

set -euo pipefail

# Convert the genome BAMs (03) to BED with bedtools bamtobed, for read assignment (12).
# From the original bam2bed_sbatch.sh (bedtools bamtobed; BED6: chr, start, end, read, MAPQ, strand)
# Input:   ../processed/genome_alignments/<library>_ncRNAfiltered_mappedto<genome>.sorted.bam   (03_srnaseq_map_reads_genome.sh)
# Output:  ../processed/read_beds/<library>_ncRNAfiltered_mappedto<genome>.bed

bam_dir="../processed/genome_alignments"
out_dir="../processed/read_beds"
mkdir -p "$out_dir"
export bam_dir out_dir

convert_bam_to_bed() {
    local file="$1"
    local out_file="${file/.sorted.bam/.bed}"
    echo "bam file: $file -> bed file: $out_file"
    bedtools bamtobed -i "${bam_dir}/${file}" > "${out_dir}/${out_file}"
}
export -f convert_bam_to_bed

# full-length genome BAMs only (not the 23-30 nt filtered BAMs from 07)
find "$bam_dir" -maxdepth 1 -type f -name "*_ncRNAfiltered_mappedto*.sorted.bam" ! -name "*_filtered.sorted.bam" -printf "%f\n" | \
    parallel --line-buffer --jobs 4 convert_bam_to_bed {1}

echo "BED files saved to $out_dir."
