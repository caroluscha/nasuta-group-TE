#!/bin/bash
#SBATCH --job-name=intergenic
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# Intergenic regions = genome minus genes and TEs (BED and SAF for featureCounts)
# Run from reference/scripts/
# Inputs:  ../annotations/<genome>_gene.bed, ../annotations/<genome>.fasta.out_TE_only.bed, ../genomes/<genome>.fasta.fai
# Outputs: ../annotations/<genome>_intergenic_regions.bed and .saf

saf_dir="../annotations"
geno_dir="../genomes"
species=(dalbomicans_03 dkepuluana_03 dnasuta_00 dpallidifrons_PN175 dsulfurigaster_01)

for spec in "${species[@]}"; do
    gene_bed="${saf_dir}/${spec}_gene.bed"
    TE_bed="${saf_dir}/${spec}.fasta.out_TE_only.bed"
    fai_file="${geno_dir}/${spec}.fasta.fai"
    out_bed="${saf_dir}/${spec}_intergenic_regions.bed"
    out_saf="${saf_dir}/${spec}_intergenic_regions.saf"

    # keep contigs in the genome, merge genes + TEs, then take the complement
    cat "$gene_bed" "$TE_bed" | \
    awk 'NR==FNR {valid_chrs[$1]; next} $1 in valid_chrs' "$fai_file" - | \
    bedtools sort -i - -faidx "$fai_file" | \
    bedtools merge -i - | \
    bedtools complement -i - -g "$fai_file" > "$out_bed"

    awk -v OFS='\t' 'BEGIN {print "GeneID", "Chr", "Start", "End", "Strand"} {print "intergenic_region_"$1"_"$2"_"$3, $1, $2+1, $3, "+"}' "$out_bed" > "$out_saf"
    echo "Done with $spec intergenic regions bed and saf"
done
