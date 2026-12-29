#!/bin/bash
#SBATCH --job-name=faidx
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# samtools faidx (.fai) for every FASTA used by the pipelines
# Run from reference/scripts/setup/
# Outputs: <fasta>.fai next to each FASTA
#   species genomes   -> windows, intergenic regions, coverage (-sorted), read splitting
#   hybrid genomes    -> ChIP-seq
#   dmel spike-in     -> splitting ChIP reads by genome
#   TE consensus      -> TE list, whole-TE BED, TE coverage
#   dvir ncRNA/miRNA  -> small RNA miRNA counts

geno_dir="../../genomes"
te_dir="../../te_consensus"
srna_dir="../../srna_filters"

GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)
SPIKE_GENOME="dmel-all-chromosome-r6.61"

fastas=("${geno_dir}/${SPIKE_GENOME}.fasta"
        "${te_dir}/nasuta_group_consesus_repeat.fasta"
        "${srna_dir}/dvir_ncRNA.fasta"
        "${srna_dir}/dvir_miRNA.fasta")
for genome in "${GENOMES[@]}"; do
    fastas+=("${geno_dir}/${genome}.fasta"
             "${geno_dir}/${genome}_${SPIKE_GENOME}_hybrid_genome.fasta")
done

for fasta in "${fastas[@]}"; do
    if [[ ! -f "$fasta" ]]; then echo "ERROR: missing $fasta" >&2; exit 1; fi
    if [[ -s "${fasta}.fai" ]]; then echo "[skip] exists: ${fasta}.fai"; continue; fi
    echo "samtools faidx $fasta"
    samtools faidx "$fasta"
done

echo "All .fai files made!"
