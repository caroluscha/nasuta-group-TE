#!/bin/bash
#SBATCH --job-name=map_wgs_genome
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=48:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from wgs/scripts/)
# ----------------------------------------------------
reads_dir="../processed/trimmed_reads"
geno_dir="../../reference/genomes"
out_dir="../processed/genome_alignments"
meta_dir="../../reference/metadata"

# Metadata file containing your WGS sample IDs and their species genome
# Format: Sample_ID (Column 1), Genome (Column 2, without .fasta)
wgs_meta="${meta_dir}/wgs_metadata.tsv"

mkdir -p "$out_dir"
export reads_dir geno_dir out_dir

# ----------------------------------------------------
# 2. Tasks File Generation
# ----------------------------------------------------
tasks_file="wgs_genome_tasks.tmp"
# Extract WGS sample IDs and genomes (Skip header)
awk -F '\t' 'NR > 1 {print $1, $2}' "$wgs_meta" > "$tasks_file"

# ----------------------------------------------------
# 3. Mapping & Sorting Execution Function
# ----------------------------------------------------
run_wgs_genome_mapping() {
    set -e

    local sample_id=$1
    local genome=$2
    local ref_path="${geno_dir}/${genome}.fasta"

    # Locate Trim Galore paired-end output files
    local fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}*val_1*.f*q*" -printf "%p\n" -quit)
    local fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}*val_2*.f*q*" -printf "%p\n" -quit)

    # Safety check for missing files
    if [[ ! -f "$ref_path" || -z "$fasta1" || -z "$fasta2" ]]; then
        echo "ERROR: Missing reference or trimmed reads for $sample_id. Skipping."
        return 0
    fi

    local final_out_bam="${out_dir}/${sample_id}_mappedto_${genome}.sorted.bam"

    if [[ -s "$final_out_bam" ]]; then
        echo "SKIPPING $sample_id: Sorted BAM already exists."
        return 0
    fi

    echo "Starting genome mapping for: $sample_id (genome: $genome)"

    # Run BWA mem (using 18 threads) piped directly into samtools sort (using 6 threads) = 24 CPUs total
    bwa mem -t 18 "$ref_path" "$fasta1" "$fasta2" | \
        samtools sort -@ 6 -O bam -o "$final_out_bam" -

    samtools index "$final_out_bam"

    echo "Finished mapping: $sample_id"
}
export -f run_wgs_genome_mapping
# ----------------------------------------------------

echo "Starting parallel WGS mapping to species genomes..."

# Execute parallel jobs (e.g., 1 sample at a time using all 24 cores, or 2 samples using 12 cores each)
parallel --line-buffer --jobs 1 --colsep ' ' \
    run_wgs_genome_mapping {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All WGS genome alignments complete! BAM files saved to $out_dir."
