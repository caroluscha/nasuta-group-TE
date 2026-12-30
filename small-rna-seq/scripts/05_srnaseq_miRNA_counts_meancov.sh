#!/bin/bash
#SBATCH --job-name=miRNA_cov_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

set -euo pipefail

# Read counts and mean coverage over each whole microRNA, from the microRNA BAMs (04).
# Same bedtools commands as the original runCounts_sbatch.sh + run_coverage_counts.sh (-counts)
# and runCoverageMean_sbatch.sh + run_coverage_mean.sh (-mean)
# Inputs:  ../processed/miRNA_alignments/<library>_mappedtodvir_miRNA.sorted.bam               (04_srnaseq_map_reads_miRNA.sh)
#          ../../reference/srna_filters/dvir_miRNA.fasta.wholeseq.bed + .fasta.fai   (reference/scripts/setup/09, 03)
# Outputs in ../processed/miRNA_coverage/:
#          <library>_mappedtodvir_miRNA_wholeseq_sorted_counts.bed    read counts per microRNA   (used by 09)
#          <library>_mappedtodvir_miRNA_wholeseq_sorted_meancov.bed   mean coverage per microRNA (used by 06)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from small-rna-seq/scripts/)
# ----------------------------------------------------
bam_dir="../processed/miRNA_alignments"
filter_dir="../../reference/srna_filters"
out_dir="../processed/miRNA_coverage"

MIRNA_FASTA="dvir_miRNA.fasta"
WIN_LABEL="wholeseq"
windows="${filter_dir}/${MIRNA_FASTA}.${WIN_LABEL}.bed"
fai="${filter_dir}/${MIRNA_FASTA}.fai"

mkdir -p "$out_dir"
export bam_dir out_dir WIN_LABEL windows fai

# ----------------------------------------------------
# 2. Counts and Mean Coverage Function
# ----------------------------------------------------
run_miRNA_coverage() {
    set -e

    local bam=$1                                     # e.g. DBCC052B03_mappedtodvir_miRNA.sorted.bam
    local base="${bam%.sorted.bam}_${WIN_LABEL}"

    # read counts per microRNA
    local out_counts="${out_dir}/${base}_sorted_counts.bed"
    bedtools coverage -g "$fai" -a "$windows" -b "${bam_dir}/${bam}" -counts -sorted > "${out_counts}.temp"
    sort -k1,1 -k2,2n "${out_counts}.temp" > "$out_counts"
    rm "${out_counts}.temp"

    # mean coverage per microRNA
    local out_mean="${out_dir}/${base}_sorted_meancov.bed"
    bedtools coverage -g "$fai" -a "$windows" -b "${bam_dir}/${bam}" -mean -sorted > "${out_mean}.temp"
    sort -k1,1 -k2,2n "${out_mean}.temp" > "$out_mean"
    rm "${out_mean}.temp"

    echo "Finished: $bam"
}
export -f run_miRNA_coverage

find "$bam_dir" -maxdepth 1 -type f -name "*_mappedto${MIRNA_FASTA%.fasta}.sorted.bam" -printf "%f\n" | \
    parallel --line-buffer --jobs 4 run_miRNA_coverage {1}

echo "microRNA counts and mean coverage saved to $out_dir."
