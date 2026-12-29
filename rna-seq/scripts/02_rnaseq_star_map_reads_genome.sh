#!/bin/bash
#SBATCH --job-name=map_rnaseq_star
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from rna-seq/scripts/)
# ----------------------------------------------------
reads_dir="../processed/trimmed_reads"
geno_dir="../../reference/genomes"
out_dir="../processed/genome_alignments"
meta_dir="../../reference/metadata"

# Metadata file containing your RNA-seq sample IDs and their species genome
# Format: Sample_ID (Column 1), Genome (Column 2, without .fasta)
rna_meta="${meta_dir}/rnaseq_metadata.tsv"

# Run 4 samples at a time with 6 threads each (24 CPUs total)
JOBS=4
THREADS=6

# Memory for BAM sorting: 90% of the job's memory, split between the parallel jobs
if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    # convert MB -> bytes
    SORT_RAM=$(( SLURM_MEM_PER_NODE * 1000 * 1000 * 90 / 100 / JOBS ))
elif [[ -n "${SLURM_MEM_PER_CPU:-}" ]]; then
    SORT_RAM=$(( SLURM_MEM_PER_CPU * THREADS * 1000 * 1000 * 90 / 100 ))
else
    # fallback if no SLURM mem variables set (e.g. running locally)
    SORT_RAM=$(( 8 * 1000 * 1000 * 1000 ))   # 8 GB default
fi

mkdir -p "$out_dir"
export reads_dir geno_dir out_dir THREADS SORT_RAM

# ----------------------------------------------------
# 2. Tasks File Generation
# ----------------------------------------------------
tasks_file="rnaseq_star_tasks.tmp"
# Extract RNA-seq sample IDs and genomes (Skip header)
awk -F '\t' 'NR > 1 {print $1, $2}' "$rna_meta" > "$tasks_file"

# ----------------------------------------------------
# 3. STAR Mapping Execution Function
# ----------------------------------------------------
run_rnaseq_star_mapping() {
    set -e

    local sample_id=$1
    local genome=$2
    local star_index="${geno_dir}/${genome}.fasta_star_index"

    # Locate Trim Galore paired-end output files
    local read1=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}_*val_1*.f*q*" -printf "%p\n" -quit)
    local read2=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}_*val_2*.f*q*" -printf "%p\n" -quit)

    # Safety check for missing files
    if [[ ! -d "$star_index" || -z "$read1" || -z "$read2" ]]; then
        echo "ERROR: Missing STAR index or trimmed reads for $sample_id. Skipping."
        return 0
    fi

    local out_prefix="${out_dir}/${sample_id}_mappedto${genome}_"

    if [[ -s "${out_prefix}Aligned.sortedByCoord.out.bam" ]]; then
        echo "SKIPPING $sample_id: Sorted BAM already exists."
        return 0
    fi

    # Decompressor (works for .gz or plain fastq)
    local readcmd="cat"
    if [[ "$read1" == *.gz ]]; then
        if command -v pigz >/dev/null 2>&1; then readcmd="pigz -dc"; else readcmd="zcat"; fi
    fi

    echo "Starting STAR genome mapping for: $sample_id (genome: $genome)"

    # Spliced RNA-seq mapping (index built with GTF in reference/scripts/setup/13_index_star.sh)
    STAR --genomeDir "$star_index" \
         --readFilesIn "$read1" "$read2" \
         --readFilesCommand "$readcmd" \
         --runThreadN "$THREADS" \
         --outSAMtype BAM SortedByCoordinate \
         --outSAMattributes NH HI AS nM XS \
         --limitBAMsortRAM "$SORT_RAM" \
         --outFileNamePrefix "$out_prefix" \
         --outSAMunmapped Within KeepPairs \
         --outFilterMultimapNmax 300 \
         --twopassMode Basic

    samtools index "${out_prefix}Aligned.sortedByCoord.out.bam"

    echo "Finished mapping: $sample_id"
}
export -f run_rnaseq_star_mapping
# ----------------------------------------------------

echo "Starting parallel RNA-seq STAR mapping to species genomes..."

parallel --line-buffer --jobs "$JOBS" --colsep ' ' \
    run_rnaseq_star_mapping {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All RNA-seq genome alignments complete! BAM files saved to $out_dir."
