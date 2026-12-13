#!/bin/bash
# featureCounts of small RNA reads on genes / repeats / intergenic regions
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/subcounts.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=subcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=8:00:00

### usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY

bam_dir=../processed/mapped
saf_dir=../../reference/annotations
out_dir=../processed/subcounts/mapped
end_pattern=_21_30bp_filtered.sorted.bam

readarray -t sorted_bam< <(find "$bam_dir" -maxdepth 1 -type f -name "*${end_pattern}" -printf "%f\n")
#sorted_bam=($(ls ${bam_dir} | grep sorted.bam | grep -v repeat))

#geno_dir=../../reference/genomes
#win_sizes=(1bp 20kb)
#win_size=wholerepeat
j=$((${#sorted_bam[@]}-1))

#for i in $(seq 0 $j)
#do
#      bam=${bam_dir}/${sorted_bam[$i]}
#      win1=${bam//*mappedto/}
#      win2=${win1//.sorted.bam/}
#      out=${bam//.sorted.bam/}
#      saf_gene=${saf_dir}/$(ls $saf_dir | grep $win2 | grep _gene.saf) #for genes
#      saf_rep=${saf_dir}/$(ls $saf_dir | grep $win2 | grep .fasta.out.saf) #for repeats
#      out_file_gene=${out_dir}/${out}_gene_subcounts.txt #for genes
#      out_file_rep=${out_dir}/${out}_repeat_subcounts.txt #for repeats
#      #saf=$(ls ${saf_dir} | grep $win2 | grep _gene.saf)
#      #out_file=${out}_gene_subcounts.txt
#      k=$((${#saf_files[@]}-1))
#      for l in $(seq 0 $k)
#      do
#          saf=${saf_files[$l]}
#          out_end=${saf/*fasta.out_/}
#          out_file=${out}_${out_end/.saf/}_subcounts.txt
#          echo ""
#          echo $win2
#          echo "bam file: "$bam
#          echo "out file: "$out_file
#          echo "saf file: "$saf
	  #featureCounts -p --countReadPairs -M -O --fraction -F SAF -T 12 -a ${saf_dir}/${saf} -o ${out_dir}/${out_file} ${bam_dir}/${bam}

#      done
#done

#parallel -j 24 runCounts ::: ${inpt_all[@]}

for i in "${!sorted_bam[@]}"
do
      bam=${bam_dir}/${sorted_bam[$i]}
      win1=${sorted_bam[$i]//*mappedto/}
      win2=${win1/$end_pattern/}
      out=${sorted_bam[$i]/$end_pattern/}
      saf_gene=${saf_dir}/$(ls $saf_dir | grep $win2 | grep _gene.saf) #for genes
      saf_rep=${saf_dir}/$(ls $saf_dir | grep $win2 | grep .fasta.out.saf) #for repeats
      saf_inter=${saf_dir}/$(ls $saf_dir | grep $win2 | grep _intergenic_regions.saf) #for intergenic regions
      out_file_gene=${out_dir}/${out}_21_30bp_filtered_gene_subcounts.txt #for genes
      out_file_rep=${out_dir}/${out}_21_30bp_filtered_repeat_subcounts.txt #for repeats
      out_file_inter=${out_dir}/${out}_21_30bp_filtered_intergenic_subcounts.txt #for intergenic regions
      echo ""
      echo "bam file: "$bam
      echo "repeat saf file: "$saf_rep
      echo "gene saf file: "$saf_gene
      echo $win1
      echo $win2
      echo "repeat output file: "$out_file_rep
      echo "gene output file: "$out_file_gene

      #featureCounts -p --countReadPairs -s 2 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep $bam #for repeats
      featureCounts -s 0 -F SAF -T 12 -a $saf_gene -o $out_file_gene $bam #for genes
      featureCounts -s 0 -M -O --fraction -F SAF -T 12 -a $saf_inter -o $out_file_inter $bam
done

