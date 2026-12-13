#!/bin/bash
#SBATCH --job-name=split_sort_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
sam_dir=$(realpath "../processed/hybrid_alignments")
geno_dir=$(realpath "../../reference/genomes")
out_dir=$(realpath -m "../processed/genome_alignments")
split_script=$(realpath "../../scripts/helper_scripts/sam_jointmapsplit.pl")
meta_dir="../../reference/metadata"

chip_meta="${meta_dir}/chipseq_metadata.tsv"
SPIKE_GENOME="dmel-all-chromosome-r6.61"

# Run 4 libraries at a time with 6 threads each for sorting
JOBS=4
THREADS=6

mkdir -p "$out_dir"
export sam_dir geno_dir out_dir split_script SPIKE_GENOME THREADS

tasks_file="chipseq_split_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $9; print $2, $9}' "$chip_meta" | sort -u > "$tasks_file"

# ----------------------------------------------------
# 2. Split reads by genome (species vs D. melanogaster spike-in), sort and index
# ----------------------------------------------------
run_split_sort() {
    set -e

    local sample_id=$1
    local genome=$2
    local sam_name="${sample_id}_mappedto${genome}_${SPIKE_GENOME}_hybrid_genome.sam"
    local fai1="${geno_dir}/${genome}.fasta.fai"            # species genome
    local fai2="${geno_dir}/${SPIKE_GENOME}.fasta.fai"      # spike-in genome

    if [[ ! -f "${sam_dir}/${sam_name}" ]]; then
        echo "ERROR: Missing SAM for $sample_id. Skipping."
        return 0
    fi

    local outBam1="${out_dir}/${sample_id}_mappedto${genome}.sorted.bam"
    local outBam2="${out_dir}/${sample_id}_mappedto${SPIKE_GENOME}.sorted.bam"

    # sam_jointmapsplit.pl writes <sam>.split1.sam (species) and <sam>.split2.sam (spike-in) in the current folder
    cd "$out_dir"
    perl "$split_script" "$fai1" "$fai2" "${sam_dir}/${sam_name}"
    local split1sam="${sam_name%.sam}.split1.sam"
    local split2sam="${sam_name%.sam}.split2.sam"

    samtools view -Suh "$split1sam" | samtools sort -T "${sample_id}_1" -O bam -@ "$THREADS" -o "$outBam1" -
    samtools view -Suh "$split2sam" | samtools sort -T "${sample_id}_2" -O bam -@ "$THREADS" -o "$outBam2" -
    rm "$split1sam" "$split2sam"

    samtools index -@ "$THREADS" "$outBam1"
    samtools index -@ "$THREADS" "$outBam2"

    echo "Finished: $sample_id"
}
export -f run_split_sort

parallel --line-buffer --jobs "$JOBS" --colsep ' ' \
    run_split_sort {1} {2} :::: "$tasks_file"

rm "$tasks_file"
echo "All ChIP-seq BAMs split, sorted and indexed! Saved to $out_dir."
