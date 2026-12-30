#!/bin/bash
#SBATCH --job-name=bwa_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00

set -euo pipefail

# BWA indexes
#   species genomes  -> WGS mapping to the genome (wgs 03)
#   TE consensus     -> WGS mapping to TEs (wgs 02)
#   hybrid genomes   -> ChIP-seq mapping with the dmel spike-in (chip-seq 02)
# Run from reference/scripts/setup/

geno_dir="../../genomes"
te_dir="../../te_consensus"
SPIKE_GENOME="dmel-all-chromosome-r6.61"
GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

fastas=("${te_dir}/nasuta_group_consesus_repeat.fasta")
for genome in "${GENOMES[@]}"; do
    fastas+=("${geno_dir}/${genome}.fasta"
             "${geno_dir}/${genome}_${SPIKE_GENOME}_hybrid_genome.fasta")
done

for fasta in "${fastas[@]}"; do
    if [[ ! -f "$fasta" ]]; then echo "ERROR: missing $fasta" >&2; exit 1; fi
    if [[ -s "${fasta}.bwt" ]]; then echo "[skip] exists: ${fasta}.bwt"; continue; fi
    echo "bwa index $fasta"
    bwa index "$fasta"
done

echo "BWA indexes done!"
