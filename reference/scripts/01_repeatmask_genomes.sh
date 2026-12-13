#!/bin/bash
#SBATCH --job-name=repmask
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=120:00:00

set -euo pipefail

# Annotate repeats in each (unmasked) species genome with RepeatMasker, using the TE consensus library
# NOTE: reconstructed. The original RepeatMasker command was not saved; output folders follow the
# original layout (<genome>.RM/<genome>.fasta.out, .out.gff)
# Run from reference/scripts/

# ----------------------------------------------------
# 1. Global Directories & Parameters (Relative paths from reference/scripts/)
# ----------------------------------------------------
geno_dir="../genomes"
te_dir="../te_consensus"
anno_dir="../annotations"

TE_LIBRARY="nasuta_group_consesus_repeat.fasta"
TE_PATH="${te_dir}/${TE_LIBRARY}"

GENOMES=(
    "dalbomicans_03.fasta"
    "dnasuta_00.fasta"
    "dkepuluana_03.fasta"
    "dsulfurigaster_01.fasta"
    "dpallidifrons_PN175.fasta"
)

# ----------------------------------------------------
# 2. RepeatMasker for each genome
# ----------------------------------------------------
for GENOME_FASTA in "${GENOMES[@]}"; do
    GENOME_PATH="${geno_dir}/${GENOME_FASTA}"
    out_dir="${anno_dir}/${GENOME_FASTA%.fasta}.RM"
    mkdir -p "$out_dir"

    echo "Genome: ${GENOME_PATH}"
    echo "Repeat library: ${TE_PATH}"
    echo "Output dir: ${out_dir}"

    RepeatMasker -pa 24 -e rmblast -s -a -gff -lib "$TE_PATH" -dir "$out_dir" "$GENOME_PATH"
done

echo "All genomes repeat masked!"
