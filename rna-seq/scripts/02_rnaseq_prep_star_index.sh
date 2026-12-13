#!/bin/bash
#SBATCH --job-name=star_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=24:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories & Parameters (Relative paths from rna-seq/scripts/)
# ----------------------------------------------------
geno_dir="../../reference/genomes"
anno_dir="../../reference/annotations"

THREADS=24
READ_LENGTH=100
SJDB_OVERHANG=$((READ_LENGTH - 1))   # STAR recommends read length - 1

# The species genomes (gene GTF for each genome: <genome>.fasta.gtf)
GENOMES=(
    "dalbomicans_03.fasta"
    "dnasuta_00.fasta"
    "dkepuluana_03.fasta"
    "dsulfurigaster_01.fasta"
    "dpallidifrons_PN175.fasta"
)

# ----------------------------------------------------
# 2. Build a STAR index for each genome
# ----------------------------------------------------
for GENOME_FASTA in "${GENOMES[@]}"; do
    GENOME_PATH="${geno_dir}/${GENOME_FASTA}"
    GTF_PATH="${anno_dir}/${GENOME_FASTA}.gtf"
    STAR_INDEX="${GENOME_PATH}_star_index"

    echo "=========================================================="
    echo "Genome: ${GENOME_PATH}"
    echo "GTF: ${GTF_PATH}"
    echo "STAR index: ${STAR_INDEX}"
    echo "=========================================================="

    if [[ ! -f "$GENOME_PATH" || ! -f "$GTF_PATH" ]]; then
        echo "ERROR: Missing genome or GTF for ${GENOME_FASTA}!"
        exit 1
    fi

    if [[ -f "${STAR_INDEX}/SA" ]]; then
        echo "SKIPPING ${GENOME_FASTA}: STAR index already exists."
        continue
    fi

    mkdir -p "$STAR_INDEX"

    STAR --runMode genomeGenerate \
         --runThreadN "$THREADS" \
         --genomeDir "$STAR_INDEX" \
         --genomeFastaFiles "$GENOME_PATH" \
         --sjdbGTFfile "$GTF_PATH" \
         --sjdbOverhang "$SJDB_OVERHANG"
done

echo "All STAR indices complete!"
