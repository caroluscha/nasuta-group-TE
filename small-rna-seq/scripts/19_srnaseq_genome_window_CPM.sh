#!/bin/bash
#SBATCH --job-name=window_CPM_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

set -euo pipefail

# Small RNA read counts in 20kb genome windows and CPM (counts * 1e6 / mapped reads + 0.01), for Figure S8.
# From the original runCounts_sbatch.sh + run_coverage_counts.sh (bedtools coverage -counts) and
# get_CPM_sbatch.sh + get_CPM.R (same CPM formula). Mapped reads = number of mapped reads in each BAM
# (samtools view -c -F 4), the same totals as the "# of mapped reads" column of srnaseq_metadata.tsv.
# Inputs:  ../processed/genome_alignments/<library>_mappedto<genome>.sorted.bam   (18_srnaseq_map_all_reads_genome.sh)
#          ../../reference/genomes/<genome>_20kb.bed, <genome>.fasta.fai          (reference/scripts/setup/09, 03)
# Outputs in ../processed/genome_coverage/20kb/:
#          <library>_mappedto<genome>_20kb_sorted_counts.bed
#          <library>_mappedto<genome>_20kb_CPM.bed       (chr, start, end, CPM)

bam_dir="../processed/genome_alignments"
geno_dir="../../reference/genomes"
out_dir="../processed/genome_coverage/20kb"
WIN_LABEL="20kb"

mkdir -p "$out_dir"
export bam_dir geno_dir out_dir WIN_LABEL

window_CPM() {
    set -e
    set -o pipefail
    local bam=$1
    local base="${bam%.sorted.bam}"                 # <library>_mappedto<genome>
    local genome="${base##*_mappedto}"
    local windows="${geno_dir}/${genome}_${WIN_LABEL}.bed"
    local fai="${geno_dir}/${genome}.fasta.fai"
    local counts="${out_dir}/${base}_${WIN_LABEL}_sorted_counts.bed"
    local cpm="${out_dir}/${base}_${WIN_LABEL}_CPM.bed"

    echo "bam: $bam  windows: $windows"
    bedtools coverage -g "$fai" -a "$windows" -b "${bam_dir}/${bam}" -counts -sorted > "${counts}.temp"
    sort -k1,1 -k2,2n "${counts}.temp" > "$counts"
    rm "${counts}.temp"

    local mapped=$(samtools view -c -F 4 "${bam_dir}/${bam}")
    echo "mapped reads for $bam: $mapped"
    awk -v m="$mapped" 'BEGIN{OFS="\t"} {print $1, $2, $3, $4 * 1000000 / m + 0.01}' "$counts" > "$cpm"
}
export -f window_CPM

# all-read genome BAMs from 18 only (no "ncRNAfiltered" in the name)
find "$bam_dir" -maxdepth 1 -type f -name "*_mappedto*.sorted.bam" ! -name "*ncRNAfiltered*" -printf "%f\n" | \
    parallel --line-buffer --jobs 4 window_CPM {1}

echo "Window counts and CPM saved to $out_dir."
