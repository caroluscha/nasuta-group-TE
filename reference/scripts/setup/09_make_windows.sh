#!/bin/bash
#SBATCH --job-name=windows
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=1:00:00

set -euo pipefail

# Window BED files made from the .fai files (03_index_samtools_faidx.sh)
#   ../../genomes/<genome>_20kb.bed                               20kb genome windows (WGS, ChIP-seq, small RNA 19, repeat fraction)
#   ../../te_consensus/nasuta_group_consesus_repeat.whole.bed     one interval per whole TE consensus (WGS, ChIP-seq)
#   ../../srna_filters/dvir_miRNA.fasta.wholeseq.bed              one interval per whole miRNA (small RNA 05, 06)
# Windows follow .fai order, as needed by bedtools coverage -sorted
# Run from reference/scripts/setup/

geno_dir="../../genomes"
te_dir="../../te_consensus"
srna_dir="../../srna_filters"

WIN_SIZES=(20000)
WIN_LABELS=("20kb")
GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

# 20kb genome windows
for k in "${!WIN_SIZES[@]}"; do
    for genome in "${GENOMES[@]}"; do
        fai="${geno_dir}/${genome}.fasta.fai"
        win_bed="${geno_dir}/${genome}_${WIN_LABELS[$k]}.bed"
        if [[ ! -f "$fai" ]]; then echo "ERROR: missing $fai" >&2; exit 1; fi
        bedtools makewindows -g "$fai" -w "${WIN_SIZES[$k]}" > "$win_bed"
        echo "Made $win_bed"
    done
done

# Whole-sequence windows (one interval per sequence)
for fasta in "${te_dir}/nasuta_group_consesus_repeat.fasta" "${srna_dir}/dvir_miRNA.fasta"; do
    if [[ ! -f "${fasta}.fai" ]]; then echo "ERROR: missing ${fasta}.fai" >&2; exit 1; fi
done
awk -v OFS='\t' '{print $1, 0, $2}' "${te_dir}/nasuta_group_consesus_repeat.fasta.fai" > "${te_dir}/nasuta_group_consesus_repeat.whole.bed"
awk -v OFS='\t' '{print $1, 0, $2}' "${srna_dir}/dvir_miRNA.fasta.fai" > "${srna_dir}/dvir_miRNA.fasta.wholeseq.bed"

echo "Window files made!"
