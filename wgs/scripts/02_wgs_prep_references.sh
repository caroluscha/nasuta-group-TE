#!/bin/bash
#SBATCH --job-name=prep_ref
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=120:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories & Parameters
# ----------------------------------------------------
# Relative paths from wgs/scripts/
te_dir="../../reference/te_consensus"
geno_dir="../../reference/genomes"

# The SINGLE unified TE consensus library
TE_LIBRARY="nasuta_group_consesus_repeat.fasta"
TE_PATH="${te_dir}/${TE_LIBRARY}"

# Window size for genome coverage (used in 06)
WIN_SIZE=20000
WIN_LABEL="20kb"

# The species genomes (used to normalize TE consensus coverage)
GENOMES=(
    "dalbomicans_03.fasta"
    "dnasuta_00.fasta"
    "dkepuluana_03.fasta"
    "dsulfurigaster_01.fasta"
    "dpallidifrons_PN175.fasta"
)

# ----------------------------------------------------
# 2. Prepare the Common TE Library
# ----------------------------------------------------
echo "=========================================================="
echo "Generating indices for ${TE_LIBRARY}..."
echo "=========================================================="

if [[ ! -f "$TE_PATH" ]]; then
    echo "ERROR: ${TE_LIBRARY} not found in ${te_dir}!"
    exit 1
fi

# Generate BWA and samtools indices
if [[ ! -f "${TE_PATH}.bwt" ]]; then bwa index "$TE_PATH"; fi
if [[ ! -f "${TE_PATH}.fai" ]]; then samtools faidx "$TE_PATH"; fi

# Generate the whole-TE BED file
TE_BED="${te_dir}/${TE_LIBRARY%.fasta}.whole.bed"
if [[ ! -f "$TE_BED" ]]; then
    echo "Generating whole-TE BED file..."
    awk '{print $1"\t0\t"$2}' "${TE_PATH}.fai" > "$TE_BED"
fi

# ----------------------------------------------------
# 3. Prepare the Species Genomes
# ----------------------------------------------------
for GENOME_FASTA in "${GENOMES[@]}"; do
    GENOME_PATH="${geno_dir}/${GENOME_FASTA}"

    echo "=========================================================="
    echo "Generating indices for ${GENOME_FASTA}..."
    echo "=========================================================="

    if [[ ! -f "$GENOME_PATH" ]]; then
        echo "ERROR: ${GENOME_FASTA} not found in ${geno_dir}!"
        exit 1
    fi

    if [[ ! -f "${GENOME_PATH}.bwt" ]]; then bwa index "$GENOME_PATH"; fi
    if [[ ! -f "${GENOME_PATH}.fai" ]]; then samtools faidx "$GENOME_PATH"; fi

    # Generate genome windows (in .fai order, as needed by bedtools coverage -sorted)
    WIN_BED="${geno_dir}/${GENOME_FASTA%.fasta}_${WIN_LABEL}.bed"
    if [[ ! -f "$WIN_BED" ]]; then
        echo "Generating ${WIN_LABEL} windows..."
        bedtools makewindows -g "${GENOME_PATH}.fai" -w "$WIN_SIZE" > "$WIN_BED"
    fi
done

echo "=========================================================="
echo "TE consensus library and species genomes indexed; genome windows made!"
