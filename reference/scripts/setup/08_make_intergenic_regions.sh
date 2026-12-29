#!/bin/bash
#SBATCH --job-name=intergenic
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=1:00:00

set -euo pipefail

# Intergenic regions = genome minus genes and TEs (BED and SAF for featureCounts)  (from make_intergenic_bed.sh)
# Run from reference/scripts/setup/
# Inputs:  ../../annotations/<genome>_gene.bed                  (06_make_gene_saf_bed.R)
#          ../../annotations/<genome>.fasta.out_TE_only.bed     (07_make_repeat_annotations.R)
#          ../../genomes/<genome>.fasta.fai                     (03_index_samtools_faidx.sh)
# Outputs: ../../annotations/<genome>_intergenic_regions.bed and .saf

anno_dir="../../annotations"
geno_dir="../../genomes"
GENOMES=(dalbomicans_03 dkepuluana_03 dnasuta_00 dpallidifrons_PN175 dsulfurigaster_01)

for genome in "${GENOMES[@]}"; do
    gene_bed="${anno_dir}/${genome}_gene.bed"
    TE_bed="${anno_dir}/${genome}.fasta.out_TE_only.bed"
    fai_file="${geno_dir}/${genome}.fasta.fai"
    out_bed="${anno_dir}/${genome}_intergenic_regions.bed"
    out_saf="${anno_dir}/${genome}_intergenic_regions.saf"

    for f in "$gene_bed" "$TE_bed" "$fai_file"; do
        if [[ ! -f "$f" ]]; then echo "ERROR: missing $f" >&2; exit 1; fi
    done

    # keep contigs in the genome, merge genes + TEs, then take the complement
    cat "$gene_bed" "$TE_bed" | \
    awk 'NR==FNR {valid_chrs[$1]; next} $1 in valid_chrs' "$fai_file" - | \
    bedtools sort -i - -faidx "$fai_file" | \
    bedtools merge -i - | \
    bedtools complement -i - -g "$fai_file" > "$out_bed"

    awk -v OFS='\t' 'BEGIN {print "GeneID", "Chr", "Start", "End", "Strand"} {print "intergenic_region_"$1"_"$2"_"$3, $1, $2+1, $3, "+"}' "$out_bed" > "$out_saf"
    echo "Done with $genome intergenic regions bed and saf"
done
