#!/bin/bash
#SBATCH --job-name=map_genome_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# Map ncRNA-filtered small RNA reads to each species genome with bowtie (v1), then sort to BAM.
# Same bowtie command as the original runMapping_sRNA_sbatch.sh + run_mapping_sRNA.sh
# Inputs:  ../processed/ncRNA_filtered_reads/<library>_ncRNAfiltered.fq          (02_srnaseq_ncRNA_filter.sh)
#          ../../reference/genomes/<genome>.fasta bowtie index           (reference/scripts/setup/12_index_bowtie.sh)
# Outputs: ../processed/genome_alignments/<library>_ncRNAfiltered_mappedto<genome>.sorted.bam   (used by 07, 11)
#          ../processed/genome_unmapped_reads/<library>_ncRNAfiltered_unmapped.fq          (reads not mapping to the genome)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from small-rna-seq/scripts/)
# ----------------------------------------------------
reads_dir="../processed/ncRNA_filtered_reads"
geno_dir="../../reference/genomes"
out_dir="../processed/genome_alignments"
unmapped_dir="../processed/genome_unmapped_reads"
meta_dir="../../reference/metadata"

srna_meta="${meta_dir}/srnaseq_metadata.tsv"

# Run 4 libraries at a time with 6 threads each (24 CPUs total)
JOBS=4
THREADS=6

mkdir -p "$out_dir" "$unmapped_dir"
export reads_dir geno_dir out_dir unmapped_dir THREADS

# ----------------------------------------------------
# 2. Genome Mapping Function
# ----------------------------------------------------
run_srna_genome_mapping() {
    set -e
    set -o pipefail

    local library=$1
    local genome_fasta=$2                                   # e.g. dalbomicans_03.fasta (metadata column 9)
    local read1="${reads_dir}/${library}_ncRNAfiltered.fq"
    local geno_path="${geno_dir}/${genome_fasta}"

    if [[ ! -s "$read1" || ! -s "${geno_path}.1.ebwt" ]]; then
        echo "ERROR: Missing ncRNA-filtered reads or bowtie index for $library. Skipping."
        return 0
    fi

    local prefix="${library}_ncRNAfiltered"
    local out_bam="${out_dir}/${prefix}_mappedto${genome_fasta%.fa*}.sorted.bam"
    local unmapped="${unmapped_dir}/${prefix}_unmapped.fq"

    echo "Library: $library"
    echo "Reads: $read1"
    echo "Genome index: $geno_path"
    echo "Sorted BAM: $out_bam"
    bowtie -v 1 -k 1 --best -p "$THREADS" --un "$unmapped" -x "$geno_path" "$read1" -S \
        | samtools sort -@ "$THREADS" -T "${out_dir}/${prefix}_tmp" -o "$out_bam"
}
export -f run_srna_genome_mapping

# every library in the small RNA metadata: library (column 1) and genome FASTA (column 9)
awk -F '\t' 'NR > 1 {print $1, $9}' "$srna_meta" | \
    parallel --line-buffer --jobs "$JOBS" --colsep ' ' run_srna_genome_mapping {1} {2}

echo "Small RNA genome mapping complete! BAM files saved to $out_dir."
