#!/bin/bash
#SBATCH --job-name=ncRNA_read_len_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00

set -euo pipefail

# ncRNA READS ONLY: read length distribution of reads that mapped to the D. virilis ncRNAs
# (the "Other ncRNA" category in Figure 3A). Length tables for TE, other repeat, gene and unannotated
# reads come from 12_srnaseq_assign_reads.sh.
# Same command as the original get_read_len_bam_sbatch.sh (mapped, primary alignments only: -F 0x904)
# Input:   ../processed/ncRNA_alignments/<library>_mappedtodvir_ncRNA.sorted.bam               (02_srnaseq_ncRNA_filter.sh)
# Output:  ../processed/read_feature_assignment/<library>_mappedtodvir_ncRNA_read_len_distrib.txt   (length, read count)

###directories
aln_dir=../processed/ncRNA_alignments
out_dir=../processed/read_feature_assignment
mkdir -p "$out_dir"

files=($(ls "$aln_dir" | grep "_mappedtodvir_ncRNA.sorted.bam$"))

for file in "${files[@]}"
do
    out_file=${file/.sorted.bam/_read_len_distrib.txt}
    echo ""
    echo "alignment file: "$file
    echo "output file: "$out_file
    samtools view -F 0x904 "${aln_dir}/${file}" | \
	 awk '{print length($10)}' | \
	 sort | uniq -c | \
	 awk '{print $2"\t"$1}' > "${out_dir}/${out_file}"
done
