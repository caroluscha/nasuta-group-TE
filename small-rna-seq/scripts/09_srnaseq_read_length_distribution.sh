#!/bin/bash
# Read length distributions per library
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/get_read_len_bam_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=read_len
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

###directories
bam_dir=../processed/mapped
out_dir=../processed/subcounts/size_distr
files=($(ls $bam_dir | grep bam | grep dvir_ncRNA | grep -v unmapped))

j=$((${#files[@]}-1))

for i in $(seq 0 $j)
do
    file=${files[$i]}
    #out_file=${file/.bam/_read_len_distrib.txt}
    out_file=${file/.sorted.bam/_read_len_distrib.txt}
    echo ""
    echo "bam file: "$file
    echo "output file: "$out_file
    #samtools view -F 0x904 "${bam_dir}/${file}" | \
    samtools view -F 0x904 "${bam_dir}/${file}" | \
	 awk '{print length($10)}' | \
	 sort | uniq -c | \
	 awk '{print $2"\t"$1}' > "${out_dir}/${out_file}"
done
