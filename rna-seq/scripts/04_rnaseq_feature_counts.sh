#!/bin/bash
#SBATCH --job-name=featcounts_rnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=8:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from rna-seq/scripts/)
# ----------------------------------------------------
bam_dir="../processed/genome_alignments"
saf_dir="../../reference/annotations"
out_dir="../processed/featcounts"
meta_dir="../../reference/metadata"

# Metadata file containing your RNA-seq sample IDs and their species genome
# Format: Sample_ID (Column 1), Genome (Column 2, without .fasta)
rna_meta="${meta_dir}/rnaseq_metadata.tsv"

# Run 2 samples at a time with 12 threads each (24 CPUs total)
JOBS=2
THREADS=12

mkdir -p "$out_dir"
export bam_dir saf_dir out_dir THREADS

# ----------------------------------------------------
# 2. Tasks File Generation
# ----------------------------------------------------
tasks_file="rnaseq_featcounts_tasks.tmp"
# Extract RNA-seq sample IDs and genomes (Skip header)
awk -F '\t' 'NR > 1 {print $1, $2}' "$rna_meta" > "$tasks_file"

# ----------------------------------------------------
# 3. featureCounts Execution Function
# ----------------------------------------------------
run_rnaseq_featcounts() {
    set -e

    local sample_id=$1
    local genome=$2
    local out="${sample_id}_mappedto${genome}"
    local bam="${bam_dir}/${out}_Aligned.sortedByCoord.out.bam"

    local saf_gene="${saf_dir}/${genome}_gene.saf"                    # genes
    local saf_rep="${saf_dir}/${genome}.fasta.out.saf"                # repeats (RepeatMasker)
    local saf_inter="${saf_dir}/${genome}_intergenic_regions.saf"     # intergenic regions

    local out_file_gene="${out_dir}/${out}_gene_featcounts_star.txt"
    local out_file_rep="${out_dir}/${out}_repeat_featcounts_star.txt"
    local out_file_inter="${out_dir}/${out}_intergenic_featcounts_star.txt"

    # Safety check for missing files
    if [[ ! -f "$bam" || ! -f "$saf_gene" || ! -f "$saf_rep" || ! -f "$saf_inter" ]]; then
        echo "ERROR: Missing BAM or SAF files for $sample_id. Skipping."
        return 0
    fi

    echo "Counting reads for: $sample_id (genome: $genome)"

    # Genes: reverse-stranded, uniquely mapped read pairs
    featureCounts -p --countReadPairs -s 2 -F SAF -T "$THREADS" -a "$saf_gene" -o "$out_file_gene" "$bam"

    # Repeats: reverse-stranded, multi-mapping and overlapping reads counted as fractions
    featureCounts -p --countReadPairs -s 2 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_rep" -o "$out_file_rep" "$bam"

    # Intergenic regions: unstranded, multi-mapping and overlapping reads counted as fractions
    featureCounts -p --countReadPairs -s 0 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_inter" -o "$out_file_inter" "$bam"

    echo "Finished: $sample_id"
}
export -f run_rnaseq_featcounts
# ----------------------------------------------------

echo "Starting featureCounts on RNA-seq genome alignments..."

parallel --line-buffer --jobs "$JOBS" --colsep ' ' \
    run_rnaseq_featcounts {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All RNA-seq featureCounts complete! Count files saved to $out_dir."
