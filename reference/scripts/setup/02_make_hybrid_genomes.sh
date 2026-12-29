#!/bin/bash
#SBATCH --job-name=hybrid_genomes
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# Make a species + D. melanogaster (spike-in) hybrid genome for each species, for ChIP-seq mapping
# Indexed later by 03_index_samtools_faidx.sh and 08_index_bwa.sh
# Run from reference/scripts/setup/
# Inputs:  ../../genomes/<genome>.fasta, ../../genomes/dmel-all-chromosome-r6.61.fasta
# Output:  ../../genomes/<genome>_dmel-all-chromosome-r6.61_hybrid_genome.fasta

geno_dir="../../genomes"
SPIKE_GENOME="dmel-all-chromosome-r6.61.fasta"
GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

SPIKE_PATH="${geno_dir}/${SPIKE_GENOME}"
if [[ ! -f "$SPIKE_PATH" ]]; then echo "ERROR: missing $SPIKE_PATH" >&2; exit 1; fi

for genome in "${GENOMES[@]}"; do
    genome_path="${geno_dir}/${genome}.fasta"
    hybrid_path="${geno_dir}/${genome}_${SPIKE_GENOME%.fasta}_hybrid_genome.fasta"
    if [[ ! -f "$genome_path" ]]; then echo "ERROR: missing $genome_path" >&2; exit 1; fi
    if [[ -s "$hybrid_path" ]]; then echo "[skip] exists: $hybrid_path"; continue; fi
    echo "Making hybrid genome: $hybrid_path"
    cat "$genome_path" "$SPIKE_PATH" > "$hybrid_path"
done

echo "Hybrid genomes made!"
