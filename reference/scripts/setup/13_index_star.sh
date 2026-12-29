#!/bin/bash
#SBATCH --job-name=star_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

set -euo pipefail

# STAR index for each species genome, built with its gene GTF (RNA-seq mapping, rna-seq 03)
# Run from reference/scripts/setup/
# Inputs:  ../../genomes/<genome>.fasta
#          ../../annotations/<genome>.fasta.gtf     (05_make_gene_gff_gtf.sh)
# Output:  ../../genomes/<genome>.fasta_star_index/

geno_dir="../../genomes"
anno_dir="../../annotations"

THREADS=24
READ_LENGTH=100
SJDB_OVERHANG=$((READ_LENGTH - 1))   # STAR recommends read length - 1
GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

for genome in "${GENOMES[@]}"; do
    genome_path="${geno_dir}/${genome}.fasta"
    gtf_path="${anno_dir}/${genome}.fasta.gtf"
    star_index="${genome_path}_star_index"

    if [[ ! -f "$genome_path" || ! -f "$gtf_path" ]]; then
        echo "ERROR: Missing genome or GTF for ${genome}!" >&2
        exit 1
    fi
    if [[ -f "${star_index}/SA" ]]; then echo "[skip] exists: $star_index"; continue; fi

    echo "STAR index: $star_index (GTF: $gtf_path)"
    mkdir -p "$star_index"
    STAR --runMode genomeGenerate \
         --runThreadN "$THREADS" \
         --genomeDir "$star_index" \
         --genomeFastaFiles "$genome_path" \
         --sjdbGTFfile "$gtf_path" \
         --sjdbOverhang "$SJDB_OVERHANG"
done

echo "STAR indexes done!"
