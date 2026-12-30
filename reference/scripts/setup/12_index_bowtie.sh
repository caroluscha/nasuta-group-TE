#!/bin/bash
#SBATCH --job-name=bowtie_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00

set -euo pipefail

# Bowtie (v1) indexes for small RNA mapping; index name = FASTA path (e.g. dalbomicans_03.fasta.1.ebwt)
#   dvir ncRNA       -> ncRNA filtering (small-rna-seq 02)
#   species genomes  -> genome mapping (small-rna-seq 03, and 18 for all reads)
#   dvir miRNA       -> miRNA mapping (small-rna-seq 04)
# Run from reference/scripts/setup/

geno_dir="../../genomes"
srna_dir="../../srna_filters"
GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

fastas=("${srna_dir}/dvir_ncRNA.fasta" "${srna_dir}/dvir_miRNA.fasta")
for genome in "${GENOMES[@]}"; do
    fastas+=("${geno_dir}/${genome}.fasta")
done

for fasta in "${fastas[@]}"; do
    if [[ ! -f "$fasta" ]]; then echo "ERROR: missing $fasta" >&2; exit 1; fi
    if [[ -s "${fasta}.1.ebwt" ]]; then echo "[skip] exists: ${fasta}.1.ebwt"; continue; fi
    echo "bowtie-build $fasta"
    bowtie-build "$fasta" "$fasta"
done

echo "Bowtie indexes done!"
