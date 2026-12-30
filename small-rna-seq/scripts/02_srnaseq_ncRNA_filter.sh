#!/bin/bash
#SBATCH --job-name=ncRNA_filter_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# Remove reads that map to D. virilis ncRNAs (miRNAs, tRNAs, rRNAs, snRNAs, snoRNAs; miRBase + Rfam) with bowtie.
# Reads that do NOT map are kept as <library>_ncRNAfiltered.fq and mapped to the species genome in 03.
# From the original runMapping_ncRNA_filter_sbatch.sh + run_mapping_ncRNA_filter.sh (same bowtie command)
# Inputs:  ../processed/trimmed_reads/<library>_*_R1_001_trimmed.fq.gz       (01_srnaseq_trim_reads.sh)
#          ../../reference/srna_filters/dvir_ncRNA.fasta bowtie index      (reference/scripts/setup/12_index_bowtie.sh)
# Outputs: ../processed/ncRNA_filtered_reads/<library>_ncRNAfiltered.fq          (reads not mapping to ncRNAs)
#          ../processed/ncRNA_alignments/<library>_mappedtodvir_ncRNA.sorted.bam  (reads mapping to ncRNAs, sorted BAM; used by 13)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from small-rna-seq/scripts/)
# ----------------------------------------------------
reads_dir="../processed/trimmed_reads"
filter_dir="../../reference/srna_filters"
out_reads_dir="../processed/ncRNA_filtered_reads"
out_bam_dir="../processed/ncRNA_alignments"
meta_dir="../../reference/metadata"

srna_meta="${meta_dir}/srnaseq_metadata.tsv"
NCRNA_INDEX="${filter_dir}/dvir_ncRNA.fasta"

# Run 4 libraries at a time with 6 threads each (24 CPUs total)
JOBS=4
THREADS=6

mkdir -p "$out_reads_dir" "$out_bam_dir"
export reads_dir out_reads_dir out_bam_dir NCRNA_INDEX THREADS

# ----------------------------------------------------
# 2. ncRNA Filtering Function
# ----------------------------------------------------
run_ncRNA_filter() {
    set -e

    local library=$1
    local read1=$(find "$reads_dir" -maxdepth 1 -type f -name "${library}_*R1_001_trimmed.fq.gz" -printf "%p\n" -quit)

    if [[ -z "$read1" ]]; then
        echo "ERROR: Missing trimmed reads for $library. Skipping."
        return 0
    fi

    local out_read="${out_reads_dir}/${library}_ncRNAfiltered.fq"
    local out_bam="${out_bam_dir}/${library}_mappedtodvir_ncRNA.sorted.bam"

    echo "Library: $library"
    echo "Trimmed reads: $read1"
    echo "Reads not mapping to ncRNAs: $out_read"
    echo "Reads mapping to ncRNAs: $out_bam"
    bowtie -v 3 -k 1 --best -S -p "$THREADS" --un "$out_read" -x "$NCRNA_INDEX" "$read1" \
        | samtools sort -@ "$THREADS" -T "${out_bam_dir}/${library}_ncRNA_tmp" -o "$out_bam"
}
export -f run_ncRNA_filter

# every library in the small RNA metadata (column 1)
awk -F '\t' 'NR > 1 {print $1}' "$srna_meta" | \
    parallel --line-buffer --jobs "$JOBS" run_ncRNA_filter {1}

echo "ncRNA filtering complete! Filtered reads saved to $out_reads_dir."
