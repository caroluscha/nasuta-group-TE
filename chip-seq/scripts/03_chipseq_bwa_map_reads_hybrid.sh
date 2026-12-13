#!/bin/bash
#SBATCH --job-name=map_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
reads_dir="../processed/trimmed_reads"
geno_dir="../../reference/genomes"
out_dir="../processed/hybrid_alignments"
meta_dir="../../reference/metadata"

# ChIP metadata: Chip_ID (Column 1), Input_ID (Column 2), Genome (Column 9)
chip_meta="${meta_dir}/chipseq_metadata.tsv"
SPIKE_GENOME="dmel-all-chromosome-r6.61"

# Run 6 libraries at a time with 4 threads each (24 CPUs total)
JOBS=6
THREADS=4

mkdir -p "$out_dir"
export reads_dir geno_dir out_dir SPIKE_GENOME THREADS

# ----------------------------------------------------
# 2. Tasks File Generation (every ChIP and input library, with its species genome)
# ----------------------------------------------------
tasks_file="chipseq_map_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $9; print $2, $9}' "$chip_meta" | sort -u > "$tasks_file"

# ----------------------------------------------------
# 3. Mapping Execution Function
# ----------------------------------------------------
run_chipseq_mapping() {
    set -e

    local sample_id=$1
    local genome=$2
    local ref_path="${geno_dir}/${genome}_${SPIKE_GENOME}_hybrid_genome.fasta"

    # Locate Trim Galore paired-end output files
    local read1=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}_*val_1*.f*q*" -printf "%p\n" -quit)
    local read2=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}_*val_2*.f*q*" -printf "%p\n" -quit)

    if [[ ! -f "$ref_path" || -z "$read1" || -z "$read2" ]]; then
        echo "ERROR: Missing hybrid genome or trimmed reads for $sample_id. Skipping."
        return 0
    fi

    local out_sam="${out_dir}/${sample_id}_mappedto${genome}_${SPIKE_GENOME}_hybrid_genome.sam"

    echo "Mapping $sample_id to the ${genome} + D. melanogaster hybrid genome"
    bwa mem -t "$THREADS" "$ref_path" "$read1" "$read2" > "$out_sam"
}
export -f run_chipseq_mapping

parallel --line-buffer --jobs "$JOBS" --colsep ' ' \
    run_chipseq_mapping {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All ChIP-seq hybrid alignments complete! SAM files saved to $out_dir."
