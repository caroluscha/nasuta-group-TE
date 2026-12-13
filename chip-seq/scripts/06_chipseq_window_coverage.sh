#!/bin/bash
#SBATCH --job-name=cov_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# Species genome BAMs (04): mean coverage in 20kb windows (for median coverage, 07)
#                           and read counts in 20kb windows (for enrichment, 08)
# TE consensus BAMs (05):   read counts over each whole TE consensus (for TE enrichment, 08)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
geno_bam_dir="../processed/genome_alignments"
te_bam_dir="../processed/te_alignments"
geno_dir="../../reference/genomes"
te_dir="../../reference/te_consensus"
meancov_dir="../processed/coverage/20kb"
counts_dir="../processed/counts/20kb"
te_counts_dir="../processed/counts/wholeTE"
meta_dir="../../reference/metadata"

chip_meta="${meta_dir}/chipseq_metadata.tsv"
WIN_LABEL="20kb"     # genome windows made in wgs/scripts/02_wgs_prep_references.sh
TE_REF="nasuta_group_consesus_repeat"

mkdir -p "$meancov_dir" "$counts_dir" "$te_counts_dir"
export geno_bam_dir te_bam_dir geno_dir te_dir meancov_dir counts_dir te_counts_dir WIN_LABEL TE_REF

tasks_file="chipseq_cov_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $9; print $2, $9}' "$chip_meta" | sort -u > "$tasks_file"

# ----------------------------------------------------
# 2. Coverage Execution Function
# ----------------------------------------------------
run_chipseq_coverage() {
    set -e

    local sample_id=$1
    local genome=$2
    local geno_bam="${geno_bam_dir}/${sample_id}_mappedto${genome}.sorted.bam"
    local te_bam="${te_bam_dir}/${sample_id}_mappedto${TE_REF}.sorted.bam"
    local windows="${geno_dir}/${genome}_${WIN_LABEL}.bed"
    local fai="${geno_dir}/${genome}.fasta.fai"
    local te_windows="${te_dir}/${TE_REF}.whole.bed"
    local te_fai="${te_dir}/${TE_REF}.fasta.fai"

    if [[ -f "$geno_bam" ]]; then
        # mean coverage in 20kb windows
        local out_mean="${meancov_dir}/${sample_id}_mappedto${genome}_${WIN_LABEL}_sorted_meancov.bed"
        bedtools coverage -g "$fai" -a "$windows" -b "$geno_bam" -mean -sorted > "${out_mean}.temp"
        sort -k1,1 -k2,2n "${out_mean}.temp" > "$out_mean"
        rm "${out_mean}.temp"

        # read counts in 20kb windows
        local out_counts="${counts_dir}/${sample_id}_mappedto${genome}_${WIN_LABEL}_sorted_counts.bed"
        bedtools coverage -g "$fai" -a "$windows" -b "$geno_bam" -counts -sorted > "${out_counts}.temp"
        sort -k1,1 -k2,2n "${out_counts}.temp" > "$out_counts"
        rm "${out_counts}.temp"
    else
        echo "ERROR: Missing genome BAM for $sample_id."
    fi

    if [[ -f "$te_bam" ]]; then
        # read counts over each whole TE consensus
        local out_te="${te_counts_dir}/${sample_id}_mappedto${TE_REF}_wholeTE_sorted_counts.bed"
        bedtools coverage -g "$te_fai" -a "$te_windows" -b "$te_bam" -counts -sorted > "${out_te}.temp"
        sort -k1,1 -k2,2n "${out_te}.temp" > "$out_te"
        rm "${out_te}.temp"
    else
        echo "ERROR: Missing TE BAM for $sample_id."
    fi

    echo "Finished: $sample_id"
}
export -f run_chipseq_coverage

# bedtools coverage is single-threaded, so run several libraries at once
parallel --line-buffer --jobs 12 --colsep ' ' \
    run_chipseq_coverage {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All ChIP-seq coverage and count files complete!"
