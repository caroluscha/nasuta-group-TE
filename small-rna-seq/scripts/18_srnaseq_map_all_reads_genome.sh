#!/bin/bash
#SBATCH --job-name=map_all_genome_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# Map ALL trimmed small RNA reads (no ncRNA filter) to each species genome with bowtie (v1), then sort to BAM.
# Used only for the genome-wide small RNA CPM plot (Figure S8; 19_srnaseq_genome_window_CPM.sh).
# Same bowtie command as the original run_mapping.sh in nasuta_group_TE_small_RNA/scripts/processing_data
# (bowtie -v 2 --best), which made the <library>_mappedto<genome>.sorted.bam files used for Figure S8.
# Inputs:  ../processed/trimmed_reads/<library>_*R1_001_trimmed.fq.gz        (01_srnaseq_trim_reads.sh)
#          ../../reference/genomes/<genome>.fasta bowtie index           (reference/scripts/setup/12_index_bowtie.sh)
# Output:  ../processed/genome_alignments/<library>_mappedto<genome>.sorted.bam   (no "ncRNAfiltered" in the name)

reads_dir="../processed/trimmed_reads"
geno_dir="../../reference/genomes"
out_dir="../processed/genome_alignments"
srna_meta="../../reference/metadata/srnaseq_metadata.tsv"

# Run 4 libraries at a time with 6 threads each (24 CPUs total)
JOBS=4
THREADS=6

mkdir -p "$out_dir"
export reads_dir geno_dir out_dir THREADS

run_srna_genome_mapping_all() {
    set -e
    set -o pipefail

    local library=$1
    local genome_fasta=$2                                   # e.g. dalbomicans_03.fasta (metadata column 9)
    local read1=$(find "$reads_dir" -maxdepth 1 -type f -name "${library}_*R1_001_trimmed.fq.gz" -printf "%p\n" -quit)
    local geno_path="${geno_dir}/${genome_fasta}"

    if [[ -z "$read1" || ! -s "${geno_path}.1.ebwt" ]]; then
        echo "ERROR: Missing trimmed reads or bowtie index for $library. Skipping."
        return 0
    fi

    local out_bam="${out_dir}/${library}_mappedto${genome_fasta%.fa*}.sorted.bam"

    echo "Library: $library"
    echo "Reads: $read1"
    echo "Genome index: $geno_path"
    echo "Sorted BAM: $out_bam"
    bowtie -v 2 --best -p "$THREADS" -x "$geno_path" "$read1" -S \
        | samtools sort -@ "$THREADS" -T "${out_dir}/${library}_all_tmp" -o "$out_bam"
}
export -f run_srna_genome_mapping_all

# every library in the small RNA metadata: library (column 1) and genome FASTA (column 9)
awk -F '\t' 'NR > 1 {print $1, $9}' "$srna_meta" | \
    parallel --line-buffer --jobs "$JOBS" --colsep ' ' run_srna_genome_mapping_all {1} {2}

echo "All-read genome mapping complete! BAM files saved to $out_dir."
