#!/bin/bash
#SBATCH --job-name=prep_hybrid_genome
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories & Parameters (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
geno_dir="../../reference/genomes"

# D. melanogaster genome used as the spike-in
SPIKE_GENOME="dmel-all-chromosome-r6.61.fasta"

# The species genomes
GENOMES=(
    "dalbomicans_03.fasta"
    "dnasuta_00.fasta"
    "dkepuluana_03.fasta"
    "dsulfurigaster_01.fasta"
    "dpallidifrons_PN175.fasta"
)

# ----------------------------------------------------
# 2. Index the spike-in genome (.fai needed to split reads after mapping)
# ----------------------------------------------------
SPIKE_PATH="${geno_dir}/${SPIKE_GENOME}"
if [[ ! -f "${SPIKE_PATH}.fai" ]]; then samtools faidx "$SPIKE_PATH"; fi

# ----------------------------------------------------
# 3. Make and index a species + D. melanogaster hybrid genome for each species
# ----------------------------------------------------
for GENOME_FASTA in "${GENOMES[@]}"; do
    GENOME_PATH="${geno_dir}/${GENOME_FASTA}"
    HYBRID_PATH="${geno_dir}/${GENOME_FASTA%.fasta}_${SPIKE_GENOME%.fasta}_hybrid_genome.fasta"

    echo "Making hybrid genome: ${HYBRID_PATH}"

    if [[ ! -f "${GENOME_PATH}.fai" ]]; then samtools faidx "$GENOME_PATH"; fi

    if [[ ! -f "$HYBRID_PATH" ]]; then
        cat "$GENOME_PATH" "$SPIKE_PATH" > "$HYBRID_PATH"
    fi

    if [[ ! -f "${HYBRID_PATH}.bwt" ]]; then bwa index "$HYBRID_PATH"; fi
done

echo "Hybrid genomes made and indexed!"
