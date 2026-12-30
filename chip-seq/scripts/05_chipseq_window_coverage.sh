#!/bin/bash
#SBATCH --job-name=cov_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# Species genome BAMs (03): mean coverage in 20kb windows (for median coverage, 06)
#                           and read counts in 20kb windows (for enrichment, 07)
# (TE counts come from featureCounts in 04)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
geno_bam_dir="../processed/genome_alignments"
geno_dir="../../reference/genomes"
meancov_dir="../processed/genome_coverage/20kb"
counts_root="../processed/genome_coverage"
meta_dir="../../reference/metadata"

chip_meta="${meta_dir}/chipseq_metadata.tsv"
WIN_LABEL="20kb"            # mean coverage windows
COUNT_WINS="20kb"           # read count windows; all made in reference/scripts/setup/09_make_windows.sh

mkdir -p "$meancov_dir"
for w in $COUNT_WINS; do mkdir -p "${counts_root}/${w}"; done
export geno_bam_dir geno_dir meancov_dir counts_root WIN_LABEL COUNT_WINS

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
    local windows="${geno_dir}/${genome}_${WIN_LABEL}.bed"
    local fai="${geno_dir}/${genome}.fasta.fai"

    if [[ -f "$geno_bam" ]]; then
        # mean coverage in 20kb windows
        local out_mean="${meancov_dir}/${sample_id}_mappedto${genome}_${WIN_LABEL}_sorted_meancov.bed"
        bedtools coverage -g "$fai" -a "$windows" -b "$geno_bam" -mean -sorted > "${out_mean}.temp"
        sort -k1,1 -k2,2n "${out_mean}.temp" > "$out_mean"
        rm "${out_mean}.temp"

        # read counts in 20kb windows
        local win
        for win in $COUNT_WINS; do
            local count_windows="${geno_dir}/${genome}_${win}.bed"
            local out_counts="${counts_root}/${win}/${sample_id}_mappedto${genome}_${win}_sorted_counts.bed"
            bedtools coverage -g "$fai" -a "$count_windows" -b "$geno_bam" -counts -sorted > "${out_counts}.temp"
            sort -k1,1 -k2,2n "${out_counts}.temp" > "$out_counts"
            rm "${out_counts}.temp"
        done
    else
        echo "ERROR: Missing genome BAM for $sample_id."
    fi

    echo "Finished: $sample_id"
}
export -f run_chipseq_coverage

# bedtools coverage is single-threaded, so run several libraries at once
parallel --line-buffer --jobs 12 --colsep ' ' \
    run_chipseq_coverage {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All ChIP-seq coverage and count files complete!"
