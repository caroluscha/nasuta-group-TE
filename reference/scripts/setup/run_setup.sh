#!/bin/bash
#SBATCH --job-name=setup
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=120:00:00

set -euo pipefail

# Make every reference file the pipelines need, in order. Run from reference/scripts/setup/
#
# Files to supply first:
#   ../../genomes/       <genome>.fasta (5 species), dmel-all-chromosome-r6.61.fasta
#   ../../annotations/   <genome>.fasta.gff (gene annotation)
#
# Already in the repo: ../../te_consensus/nasuta_group_consesus_repeat.fasta (TE consensus library),
#                     ../../srna_filters/dvir_ncRNA.fasta, dvir_miRNA.fasta
#
# Steps that find their output already made skip it, so this can be re-run.

bash    01_repeatmask_genomes.sh
bash    02_make_hybrid_genomes.sh
bash    03_index_samtools_faidx.sh
Rscript 04_make_TE_list.R
bash    05_make_gene_gff_gtf.sh
Rscript 06_make_gene_saf_bed.R
Rscript 07_make_repeat_annotations.R
bash    08_make_intergenic_regions.sh
bash    09_make_windows.sh
bash    10_repeat_fraction_windows.sh
bash    11_index_bwa.sh
bash    12_index_bowtie.sh
bash    13_index_star.sh

echo "Setup done!"
