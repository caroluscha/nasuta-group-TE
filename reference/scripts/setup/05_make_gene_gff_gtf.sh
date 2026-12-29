#!/bin/bash
#SBATCH --job-name=gene_gff_gtf
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=1:00:00

set -euo pipefail

# Gene-only GFF and gene GTF (for the STAR index) from each genome's gene annotation GFF
# Gene-only GFF: lines with feature "gene" (from copy_rename_to_gff_sbatch.sh)
# GTF: gffread -T
# Run from reference/scripts/setup/
# Input:   ../../annotations/<genome>.fasta.gff        (gene annotation, e.g. MAKER)
# Outputs: ../../annotations/<genome>_gene.gff
#          ../../annotations/<genome>.fasta.gtf

anno_dir="../../annotations"
GENOMES=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

for genome in "${GENOMES[@]}"; do
    genome_gff="${anno_dir}/${genome}.fasta.gff"
    gene_only_gff="${anno_dir}/${genome}_gene.gff"
    gene_gtf="${anno_dir}/${genome}.fasta.gtf"

    if [[ ! -f "$genome_gff" ]]; then echo "ERROR: missing $genome_gff" >&2; exit 1; fi
    echo "Gene annotation: $genome_gff"

    awk -F'\t' 'NF == 9 && $3 == "gene"' "$genome_gff" > "$gene_only_gff"
    gffread "$genome_gff" -T -o "$gene_gtf"

    echo "  $gene_only_gff ($(wc -l < "$gene_only_gff") genes)"
    echo "  $gene_gtf"
done

echo "Gene GFF and GTF files made!"
