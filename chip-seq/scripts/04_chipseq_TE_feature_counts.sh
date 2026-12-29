#!/bin/bash
#SBATCH --job-name=TE_counts_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=100:00:00

set -euo pipefail

# Count ChIP and input reads over each TE family with featureCounts, using the species genome BAMs (03)
# and the TE-only RepeatMasker annotation. Multimapping and overlapping reads count fractionally.
# From the original subcounts.sh (featureCounts) and featurecounts2bed.R (counts -> BED)
# Output: ../processed/counts/TE_only/<sample>_mappedto<genome>_TE_only_sorted_counts.bed
#         (columns: TE, 0, TE length, read count; used for TE enrichment in 07)

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
bam_dir="../processed/genome_alignments"
saf_dir="../../reference/annotations"
fc_dir="../processed/featurecounts/TE_only"
counts_dir="../processed/counts/TE_only"
meta_dir="../../reference/metadata"

chip_meta="${meta_dir}/chipseq_metadata.tsv"
THREADS=12

mkdir -p "$fc_dir" "$counts_dir"

# ----------------------------------------------------
# 2. featureCounts for every ChIP and input library
# ----------------------------------------------------
awk -F '\t' 'NR > 1 {print $1, $9; print $2, $9}' "$chip_meta" | sort -u | while read -r sample_id genome; do
    bam="${bam_dir}/${sample_id}_mappedto${genome}.sorted.bam"
    saf="${saf_dir}/${genome}.fasta.out_TE_only.saf"        # reference/scripts/setup/07_make_repeat_annotations.R

    if [[ ! -f "$bam" || ! -f "$saf" ]]; then
        echo "ERROR: Missing BAM or TE SAF for $sample_id. Skipping."
        continue
    fi

    fc_out="${fc_dir}/${sample_id}_mappedto${genome}_TE_only_subcounts.txt"
    counts_bed="${counts_dir}/${sample_id}_mappedto${genome}_TE_only_sorted_counts.bed"

    echo "bam file: $bam"
    echo "saf file: $saf"
    echo "out file: $fc_out"
    echo ""
    featureCounts -p --countReadPairs -M -O --fraction -F SAF -T "$THREADS" -a "$saf" -o "$fc_out" "$bam"

    # featureCounts table -> BED (TE, 0, Length, count), as in featurecounts2bed.R
    awk 'BEGIN{OFS="\t"} /^#/ || $1 == "Geneid" {next} {print $1, 0, $6, $7}' "$fc_out" > "$counts_bed"
done

echo "All ChIP-seq TE counts complete! Saved to $counts_dir."
