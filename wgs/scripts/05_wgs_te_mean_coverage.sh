#!/bin/bash
#SBATCH --job-name=cov_wgs_te
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=48:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from wgs/scripts/)
# ----------------------------------------------------
bam_dir="../processed/te_alignments"
te_dir="../../reference/te_consensus"
out_dir="../processed/te_coverage"
meta_dir="../../reference/metadata"

# Metadata file containing your WGS sample IDs
# Format: Sample_ID (Column 1)
wgs_meta="${meta_dir}/wgs_metadata.tsv"

# TE consensus reference (indexed in 02_wgs_prep_references.sh)
TE_REF="nasuta_group_consesus_repeat"
WIN_LABEL="wholeTE"

mkdir -p "$out_dir"
export bam_dir te_dir out_dir TE_REF WIN_LABEL

# ----------------------------------------------------
# 2. Tasks File Generation
# ----------------------------------------------------
tasks_file="wgs_te_cov_tasks.tmp"
# Extract WGS sample IDs (Skip header)
awk -F '\t' 'NR > 1 {print $1}' "$wgs_meta" > "$tasks_file"

# ----------------------------------------------------
# 3. Mean Coverage Execution Function
# ----------------------------------------------------
run_wgs_te_coverage() {
    set -e

    local sample_id=$1
    local inBam="${bam_dir}/${sample_id}_mappedto_${TE_REF}.sorted.bam"
    local windows="${te_dir}/${TE_REF}.whole.bed"   # one interval per whole TE consensus
    local fai="${te_dir}/${TE_REF}.fasta.fai"

    # Safety check for missing files
    if [[ ! -f "$inBam" || ! -f "$windows" || ! -f "$fai" ]]; then
        echo "ERROR: Missing BAM, TE bed or fai for $sample_id. Skipping."
        return 0
    fi

    local outBed="${out_dir}/${sample_id}_mappedto_${TE_REF}.${WIN_LABEL}.temp.bed"
    local sortedBed="${out_dir}/${sample_id}_mappedto_${TE_REF}_${WIN_LABEL}_sorted_meancov.bed"

    echo "Computing mean TE coverage for: $sample_id"

    # Mean depth across each whole TE consensus
    bedtools coverage -g "$fai" -a "$windows" -b "$inBam" -mean -sorted > "$outBed"
    sort -k1,1 -k2,2n "$outBed" > "$sortedBed"
    rm "$outBed"

    echo "Finished: $sample_id"
}
export -f run_wgs_te_coverage
# ----------------------------------------------------

echo "Starting WGS mean coverage over TE consensus..."

# bedtools coverage is single-threaded, so run several samples at once
parallel --line-buffer --jobs 10 --colsep ' ' \
    run_wgs_te_coverage {1} :::: "$tasks_file"

rm "$tasks_file"
echo "All WGS TE coverage files complete! Saved to $out_dir."
