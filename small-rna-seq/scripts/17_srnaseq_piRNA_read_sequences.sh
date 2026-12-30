#!/bin/bash
#SBATCH --job-name=piRNA_readseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# First 15 nt of 500,000 randomly chosen 23-30 nt genome-mapped reads per library, for the piRNA sequence logos (Figure S9).
# From the original get_bam_readseq.sh (same commands). shuf picks reads at random, so each run gives a slightly
# different subsample.
# Input:   ../processed/genome_alignments/<library>_ncRNAfiltered_mappedto<genome>_23_30bp_filtered.sorted.bam   (07_srnaseq_filter_bam_by_length.sh)
# Output:  ../processed/piRNA_read_sequences/<library>_ncRNAfiltered_mappedto<genome>_23_30bp_filtered_readseq_sub500k_15bp.txt

bam_dir="../processed/genome_alignments"
out_dir="../processed/piRNA_read_sequences"
mkdir -p "$out_dir"
export bam_dir out_dir

extract_and_subsample() {
    local file=$1
    local out_file=${file/.sorted.bam/_readseq_sub500k_15bp.txt}
    echo "bam: $file -> $out_file"
    samtools view -@ 4 "${bam_dir}/${file}" | \
        awk '{print substr($10,1,15)}' | \
        shuf -n 500000 > "${out_dir}/${out_file}"
}
export -f extract_and_subsample

find "$bam_dir" -maxdepth 1 -type f -name "*_ncRNAfiltered_*_23_30bp_filtered.sorted.bam" -printf "%f\n" | \
    parallel -j 6 extract_and_subsample {1}

echo "Read sequences saved to $out_dir."
