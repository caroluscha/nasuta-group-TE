#!/bin/bash
#SBATCH --job-name=cov_wgs_genome
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=48:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from wgs/scripts/)
# ----------------------------------------------------
bam_dir="../processed/genome_alignments"
geno_dir="../../reference/genomes"
out_dir="../processed/genome_coverage"
meta_dir="../../reference/metadata"

# Metadata file containing your WGS sample IDs and their species genome
# Format: Sample_ID (Column 1), Genome (Column 2, without .fasta)
wgs_meta="${meta_dir}/wgs_metadata.tsv"

# Window size (windows made in reference/scripts/setup/09_make_windows.sh)
WIN_LABEL="20kb"

mkdir -p "$out_dir"
export bam_dir geno_dir out_dir WIN_LABEL

# ----------------------------------------------------
# 2. Tasks File Generation
# ----------------------------------------------------
tasks_file="wgs_genome_cov_tasks.tmp"
# Extract WGS sample IDs and genomes (Skip header)
awk -F '\t' 'NR > 1 {print $1, $2}' "$wgs_meta" > "$tasks_file"

# ----------------------------------------------------
# 3. Mean Coverage Execution Function
# ----------------------------------------------------
run_wgs_genome_coverage() {
    set -e

    local sample_id=$1
    local genome=$2
    local inBam="${bam_dir}/${sample_id}_mappedto_${genome}.sorted.bam"
    local windows="${geno_dir}/${genome}_${WIN_LABEL}.bed"
    local fai="${geno_dir}/${genome}.fasta.fai"

    # Safety check for missing files
    if [[ ! -f "$inBam" || ! -f "$windows" || ! -f "$fai" ]]; then
        echo "ERROR: Missing BAM, window bed or fai for $sample_id. Skipping."
        return 0
    fi

    local outBed="${out_dir}/${sample_id}_mappedto_${genome}.${WIN_LABEL}.temp.bed"
    local sortedBed="${out_dir}/${sample_id}_mappedto_${genome}_${WIN_LABEL}_sorted_meancov.bed"

    echo "Computing ${WIN_LABEL} mean genome coverage for: $sample_id (genome: $genome)"

    # Mean depth in each genome window
    bedtools coverage -g "$fai" -a "$windows" -b "$inBam" -mean -sorted > "$outBed"
    sort -k1,1 -k2,2n "$outBed" > "$sortedBed"
    rm "$outBed"

    echo "Finished: $sample_id"
}
export -f run_wgs_genome_coverage
# ----------------------------------------------------

echo "Starting WGS mean coverage in ${WIN_LABEL} genome windows..."

# bedtools coverage is single-threaded, so run several samples at once
parallel --line-buffer --jobs 10 --colsep ' ' \
    run_wgs_genome_coverage {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All WGS genome coverage files complete! Saved to $out_dir."
