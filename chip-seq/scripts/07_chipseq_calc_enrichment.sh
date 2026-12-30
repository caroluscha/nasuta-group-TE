#!/bin/bash
#SBATCH --job-name=enrich_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

set -euo pipefail

# ChIP enrichment = log2((ChIP / ChIP median coverage + 0.01) / (input / input median coverage + 0.01))
# 1. per library in 20kb genome windows (05) and over each TE family (featureCounts, 04)
# 2. replicate averages per sample in 20kb windows
# 3. H3K9me3 normalized by H3 instead of input (20kb windows), for Figure S5
# Figures: 20kb input-normalized -> Fig 2A/B, S4 (H3 ChIP), S6 (carcass);
#          TE_only -> TE enrichment table (08) -> Fig 2C, Fig 5, S3, S12-S14; 20kb H3-normalized -> Fig S5

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
get_enrich="../../scripts/helper_scripts/get_enrich.R"
get_avg_enrich="../../scripts/helper_scripts/get_avg_enrich.R"
meta_dir="../../reference/metadata"
medcov_file="../processed/genome_coverage/nasuta_group_tes_ova_chip_median_cov_20kb.txt"

chip_meta="${meta_dir}/chipseq_metadata.tsv"
win_sizes=(20kb TE_only)

# ----------------------------------------------------
# 2. Enrichment for each ChIP library (ChIP / its input)
# ----------------------------------------------------
tail -n +2 "$chip_meta" | while IFS=$'\t' read -r chip_id input_id spec tis mark rep sample rep_name genome; do
    for win_size in "${win_sizes[@]}"; do
        if [[ "$win_size" == "TE_only" ]]; then counts_dir="../processed/featcounts"; else counts_dir="../processed/genome_coverage/${win_size}"; fi
        enrich_dir="../processed/enrich/${win_size}"
        mkdir -p "$enrich_dir"

        chip="${counts_dir}/${chip_id}_mappedto${genome}_${win_size}_sorted_counts.bed"
        input="${counts_dir}/${input_id}_mappedto${genome}_${win_size}_sorted_counts.bed"
        out_file="${enrich_dir}/${chip_id}_mappedto${genome}_${win_size}.enrich"

        echo "chip: ${chip}"
        echo "input: ${input}"
        echo "median cov file: ${medcov_file}"
        echo "output: ${out_file}"
        echo ""
        Rscript "$get_enrich" --chip "$chip" --input "$input" --medcov "$medcov_file" --enr_out "$out_file"
    done
done

# ----------------------------------------------------
# 3. H3K9me3 enrichment normalized by H3 (20kb windows; Figure S5)
#    Each H3K9me3 library is paired with the H3 library of the same species, tissue and replicate.
#    Carcass libraries are left out, as in the original nasuta_TE_metadata_chip_H3_norm.tsv
#    Output: ../processed/enrich/20kb/<chip>_mappedto<genome>_20kb_H3_norm.enrich
# ----------------------------------------------------
h3_win="20kb"
h3_pairs="chipseq_H3_norm_pairs.tmp"
awk -F '\t' 'NR > 1 && $5 == "H3" && $4 !~ /car/ {h3[$3"_"$4"_"$6] = $1}
             NR > 1 && $5 == "H3K9me3" && $4 !~ /car/ {me3[$3"_"$4"_"$6] = $1; geno[$3"_"$4"_"$6] = $9}
             END {for (k in me3) if (k in h3) print me3[k], h3[k], geno[k]}' "$chip_meta" | sort > "$h3_pairs"

while read -r chip_id h3_id genome; do
    counts_dir="../processed/genome_coverage/${h3_win}"
    enrich_dir="../processed/enrich/${h3_win}"
    chip="${counts_dir}/${chip_id}_mappedto${genome}_${h3_win}_sorted_counts.bed"
    h3="${counts_dir}/${h3_id}_mappedto${genome}_${h3_win}_sorted_counts.bed"
    out_file="${enrich_dir}/${chip_id}_mappedto${genome}_${h3_win}_H3_norm.enrich"

    echo "chip: ${chip}"
    echo "H3: ${h3}"
    echo "output: ${out_file}"
    echo ""
    Rscript "$get_enrich" --chip "$chip" --input "$h3" --medcov "$medcov_file" --enr_out "$out_file"
done < "$h3_pairs"
rm "$h3_pairs"

# ----------------------------------------------------
# 4. Average replicate enrichment for each H3K9me3 sample (20kb windows)
# ----------------------------------------------------
samples=($(awk -F '\t' 'NR > 1 && $5 == "H3K9me3" && $4 !~ /car/ {print $7}' "$chip_meta" | sort -u))
echo "sample names: ${samples[@]}"

for window_size in 20kb; do
    enrich_dir="../processed/enrich/${window_size}"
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
done

echo "All ChIP-seq enrichment files complete!"
