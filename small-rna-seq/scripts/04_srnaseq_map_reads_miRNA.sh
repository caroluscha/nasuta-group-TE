#!/bin/bash
#SBATCH --job-name=map_miRNA_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# Map trimmed small RNA reads (before ncRNA filtering) to the D. virilis mature miRNAs with bowtie (v1),
# then sort to BAM. miRNA counts are used to pick stable miRNAs for CPM normalization (05, 06, 09).
# This is a separate branch from the trimmed reads, not a continuation of 02/03: dvir_ncRNA.fasta includes all
# 328 dvir miRNAs, so ncRNA-filtered reads have no miRNA reads left to count.
# Same bowtie command and input as the original runMapping_miRNA_sbatch.sh + run_mapping_sRNA.sh
# Inputs:  ../processed/trimmed_reads/<library>_*R1_001_trimmed.fq.gz       (01_srnaseq_trim_reads.sh)
#          ../../reference/srna_filters/dvir_miRNA.fasta bowtie index      (reference/scripts/setup/12_index_bowtie.sh)
# Output:  ../processed/miRNA_alignments/<library>_mappedtodvir_miRNA.sorted.bam      (used by 05)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from small-rna-seq/scripts/)
# ----------------------------------------------------
reads_dir="../processed/trimmed_reads"
filter_dir="../../reference/srna_filters"
out_dir="../processed/miRNA_alignments"
meta_dir="../../reference/metadata"

srna_meta="${meta_dir}/srnaseq_metadata.tsv"
MIRNA_FASTA="dvir_miRNA.fasta"

# Run 4 libraries at a time with 6 threads each (24 CPUs total)
JOBS=4
THREADS=6

mkdir -p "$out_dir"
export reads_dir filter_dir out_dir MIRNA_FASTA THREADS

# ----------------------------------------------------
# 2. miRNA Mapping Function
# ----------------------------------------------------
run_srna_miRNA_mapping() {
    set -e
    set -o pipefail

    local library=$1
    local read1=$(find "$reads_dir" -maxdepth 1 -type f -name "${library}_*R1_001_trimmed.fq.gz" -printf "%p\n" -quit)
    local index_path="${filter_dir}/${MIRNA_FASTA}"

    if [[ -z "$read1" || ! -s "${index_path}.1.ebwt" ]]; then
        echo "ERROR: Missing trimmed reads or miRNA bowtie index for $library. Skipping."
        return 0
    fi

    local out_bam="${out_dir}/${library}_mappedto${MIRNA_FASTA%.fa*}.sorted.bam"

    echo "Library: $library"
    echo "Reads: $read1"
    echo "Sorted BAM: $out_bam"
    bowtie -v 1 -k 1 --best -p "$THREADS" -x "$index_path" "$read1" -S \
        | samtools sort -@ "$THREADS" -T "${out_dir}/${library}_miRNA_tmp" -o "$out_bam"
}
export -f run_srna_miRNA_mapping

# every library in the small RNA metadata (column 1)
awk -F '\t' 'NR > 1 {print $1}' "$srna_meta" | \
    parallel --line-buffer --jobs "$JOBS" run_srna_miRNA_mapping {1}

echo "miRNA mapping complete! BAM files saved to $out_dir."
