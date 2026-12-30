#!/bin/bash
#SBATCH --job-name=featcounts_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=24:00:00

set -euo pipefail

# Count 23-30 nt small RNA reads (piRNA-sized) on repeats/TEs, genes and intergenic regions with featureCounts.
# Single-end. Multimapping and overlapping reads count fractionally (-M -O --fraction),
# the same settings for all annotations. All three annotations are counted unstranded (-s 0);
# repeats are also counted by strand: -s 1 = plus strand (sense, same strand as the TE),
# -s 2 = minus strand (antisense).
# Inputs:  ../processed/genome_alignments/<library>_ncRNAfiltered_mappedto<genome>_23_30bp_filtered.sorted.bam  (07_srnaseq_filter_bam_by_length.sh)
#          ../../reference/annotations/<genome>.fasta.out.saf, <genome>_gene.saf,
#          <genome>_intergenic_regions.saf                                         (reference/scripts/setup/06-08)
# Outputs in ../processed/featcounts/ (+ .summary files), <base> = <library>_ncRNAfiltered_mappedto<genome>:
#          <base>_23_30bp_repeat_subcounts.txt       repeats / TEs   (used by 09 for piRNA CPM per TE)
#          <base>_23_30bp_plus_strand_repeat_subcounts.txt    repeats / TEs, sense reads      (used by 09)
#          <base>_23_30bp_minus_strand_repeat_subcounts.txt   repeats / TEs, antisense reads  (used by 09)
#          <base>_23_30bp_gene_subcounts.txt         genes
#          <base>_23_30bp_intergenic_subcounts.txt   intergenic regions

bam_dir="../processed/genome_alignments"
saf_dir="../../reference/annotations"
out_dir="../processed/featcounts"
end_pattern="_23_30bp_filtered.sorted.bam"
THREADS=12

mkdir -p "$out_dir"

for bam_file in $(find "$bam_dir" -maxdepth 1 -type f -name "*${end_pattern}" -printf "%f\n" | sort); do
    bam="${bam_dir}/${bam_file}"
    base="${bam_file%$end_pattern}"            # <library>_ncRNAfiltered_mappedto<genome>
    genome="${base##*_mappedto}"

    saf_rep="${saf_dir}/${genome}.fasta.out.saf"
    saf_gene="${saf_dir}/${genome}_gene.saf"
    saf_inter="${saf_dir}/${genome}_intergenic_regions.saf"

    echo ""
    echo "bam: $bam_file  (genome: $genome)"

    featureCounts -s 0 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_rep"   -o "${out_dir}/${base}_23_30bp_repeat_subcounts.txt"     "$bam"
    featureCounts -s 1 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_rep"   -o "${out_dir}/${base}_23_30bp_plus_strand_repeat_subcounts.txt"  "$bam"
    featureCounts -s 2 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_rep"   -o "${out_dir}/${base}_23_30bp_minus_strand_repeat_subcounts.txt" "$bam"
    featureCounts -s 0 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_gene"  -o "${out_dir}/${base}_23_30bp_gene_subcounts.txt"       "$bam"
    featureCounts -s 0 -M -O --fraction -F SAF -T "$THREADS" -a "$saf_inter" -o "${out_dir}/${base}_23_30bp_intergenic_subcounts.txt" "$bam"
done

echo "featureCounts done! Counts saved to $out_dir."
