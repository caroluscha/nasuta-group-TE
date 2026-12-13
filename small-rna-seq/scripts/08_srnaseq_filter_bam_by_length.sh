#!/bin/bash
# Keep reads of piRNA length
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/filter_bam_by_len.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=filter_reads
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

### Directories ###
bam_dir="../processed/mapped"

### File names ###
readarray -t bam_files< <(find "$bam_dir" -maxdepth 1 -type f -name "*_ncRNAfiltered_*sorted.bam" ! -name "*_filtered.sorted.bam" -printf "%f\n")

filter_bam_by_len () {

    file="${1}"
    dir="${2}"
    out_file="${file/.sorted.bam/_21_30bp_filtered.sorted.bam}"
    echo ""
    echo "bam file: ${file}"
    echo "output file: ${out_file}"

    samtools view -h "${dir}/${file}" | \
        awk -v MIN=21 -v MAX=30 'BEGIN {OFS="\t"}
            /^@/ {print; next}
            {seq_len = length($10); if (seq_len >= MIN && seq_len <= MAX) print}' | \
        samtools view -b | \
        samtools sort -@ 6 -o "${dir}/${out_file}"
}

export -f filter_bam_by_len

parallel -j 4 filter_bam_by_len {} "${bam_dir}" ::: "${bam_files[@]}"

#for i in $(seq 0 $j)
#do
#    file="${bam_files[$i]}"
#    out_file="${file/.sorted.bam/_23_30bp_filtered.sorted.bam}"
#    echo ""
#    echo "bam file: ${file}"
#    echo "output file: ${out_file}"
#    samtools view -h "${bam_dir}/${file}" | \
#	awk -v MIN=23 -v MAX=30 'BEGIN {OFS="\t"}
#    /^@/ {print; next}
#    {seq_len = length($10); if (seq_len >= MIN && seq_len <= MAX) print}' | \
#	samtools view -b | \
#	samtools sort -@ 6 -o "${bam_dir}/${out_file}"
#
#done
