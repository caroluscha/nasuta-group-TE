#!/bin/bash
#SBATCH --job-name=map_chipseq_te
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=48:00:00

set -euo pipefail

# NOTE: reconstructed. The TE enrichment table (09) reads enrichment from ChIP and input
# reads mapped to the TE consensus ("repeat" BAMs); the script that made those BAMs was not saved.
# This uses the same mapping as wgs/scripts/03_wgs_bwa_map_reads_te.sh.

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
reads_dir="../processed/trimmed_reads"
te_dir="../../reference/te_consensus"
out_dir="../processed/te_alignments"
meta_dir="../../reference/metadata"

chip_meta="${meta_dir}/chipseq_metadata.tsv"

# TE consensus reference (indexed in wgs/scripts/02_wgs_prep_references.sh)
TE_REF="nasuta_group_consesus_repeat"

mkdir -p "$out_dir"
export reads_dir te_dir out_dir TE_REF

tasks_file="chipseq_te_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1; print $2}' "$chip_meta" | sort -u > "$tasks_file"

# ----------------------------------------------------
# 2. Mapping & Sorting Execution Function
# ----------------------------------------------------
run_chipseq_te_mapping() {
    set -e

    local sample_id=$1
    local ref_path="${te_dir}/${TE_REF}.fasta"

    local fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}_*val_1*.f*q*" -printf "%p\n" -quit)
    local fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}_*val_2*.f*q*" -printf "%p\n" -quit)

    if [[ ! -f "$ref_path" || -z "$fasta1" || -z "$fasta2" ]]; then
        echo "ERROR: Missing reference or trimmed reads for $sample_id. Skipping."
        return 0
    fi

    local final_out_bam="${out_dir}/${sample_id}_mappedto${TE_REF}.sorted.bam"

    # Run BWA mem (18 threads) piped into samtools sort (6 threads) = 24 CPUs total
    bwa mem -t 18 "$ref_path" "$fasta1" "$fasta2" | \
        samtools sort -@ 6 -O bam -o "$final_out_bam" -
    samtools index "$final_out_bam"

    echo "Finished mapping: $sample_id"
}
export -f run_chipseq_te_mapping

parallel --line-buffer --jobs 1 \
    run_chipseq_te_mapping {1} :::: "$tasks_file"

rm "$tasks_file"
echo "All ChIP-seq TE alignments complete! BAM files saved to $out_dir."
