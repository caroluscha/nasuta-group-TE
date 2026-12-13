#!/bin/bash
#SBATCH --job-name=enrich_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

set -euo pipefail

# ChIP enrichment = log2((ChIP / ChIP median coverage + 0.01) / (input / input median coverage + 0.01))
# 1. per library in 20kb genome windows and over each whole TE consensus
# 2. replicate averages per sample in 20kb windows

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
get_enrich="../../scripts/helper_scripts/get_enrich.R"
get_avg_enrich="../../scripts/helper_scripts/get_avg_enrich.R"
meta_dir="../../reference/metadata"
medcov_file="../processed/coverage/nasuta_group_tes_ova_chip_median_cov_20kb.txt"

chip_meta="${meta_dir}/chipseq_metadata.tsv"
TE_REF="nasuta_group_consesus_repeat"

win_sizes=(20kb wholeTE)

# ----------------------------------------------------
# 2. Enrichment for each ChIP library (ChIP / its input)
# ----------------------------------------------------
tail -n +2 "$chip_meta" | while IFS=$'\t' read -r chip_id input_id spec tis mark rep sample rep_name genome; do
    for win_size in "${win_sizes[@]}"; do
        counts_dir="../processed/counts/${win_size}"
        enrich_dir="../processed/enrich/${win_size}"
        mkdir -p "$enrich_dir"

        if [[ "$win_size" == "wholeTE" ]]; then ref="$TE_REF"; else ref="$genome"; fi
        chip="${counts_dir}/${chip_id}_mappedto${ref}_${win_size}_sorted_counts.bed"
        input="${counts_dir}/${input_id}_mappedto${ref}_${win_size}_sorted_counts.bed"
        out_file="${enrich_dir}/${chip_id}_mappedto${ref}_${win_size}.enrich"

        echo "chip: ${chip}"
        echo "input: ${input}"
        echo "median cov file: ${medcov_file}"
        echo "output: ${out_file}"
        echo ""
        Rscript "$get_enrich" --chip "$chip" --input "$input" --medcov "$medcov_file" --enr_out "$out_file"
    done
done

# ----------------------------------------------------
# 3. Average replicate enrichment for each H3K9me3 sample (20kb windows)
# ----------------------------------------------------
window_size="20kb"
enrich_dir="../processed/enrich/${window_size}"
samples=($(awk -F '\t' 'NR > 1 && $5 == "H3K9me3" && $4 !~ /car/ {print $7}' "$chip_meta" | sort -u))
echo "sample names: ${samples[@]}"

for sample in "${samples[@]}"; do
    lib_names=($(awk -F '\t' -v s="$sample" '$7 == s {print $1}' "$chip_meta"))
    enrich_files=()
    for lib in "${lib_names[@]}"; do
        enrich_files+=("${enrich_dir}/${lib}_mappedto"*"_${window_size}.enrich")
    done
    files=$(printf "%s\n" "${enrich_files[@]}" | paste -sd ",")
    out="${enrich_dir}/${sample}_${window_size}_avg.enrich"
    echo "enrich files: $files"
    echo "output file: $out"
    echo ""
    Rscript "$get_avg_enrich" --enrich "$files" --out "$out"
done

echo "All ChIP-seq enrichment files complete!"
