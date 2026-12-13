#!/bin/bash
# Remove reads mapping to D. virilis ncRNAs (bowtie); keeps unmapped reads as *_ncRNAfiltered.fq
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/runMapping_ncRNA_filter_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=map
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=24:00:00

#single read mapping
#runMapping FASTQ1#FASTQ2#PREFIX#GENOMEFILE#WORKINGDIRECTORY#GENOMEDIRECTORY
# ---- merged from helper script run_mapping_ncRNA_filter.sh ----
# general use for mapping reads. generates a sam file.

#date modified: 20230526
#modified for single reads

# Stop the whole script on CTRL+C
int_handler()
{
    echo "Interrupted."
    # Kill the parent process of the script.
    kill $PPID
    exit 1
}
trap 'int_handler' INT

runMapping_ncRNA_filter () {
    ### SET UP THE SAMPLES AND GENOMES FOR MAPPING
    ## Input is in the format FASTQ1#FASTQ2#PREFIX#GENOMEFILE#WORKINGDIRECTORY#GENOMEDIRECTORY
    input=$1
    fastq1=$( echo $1 | cut -f 1 -d \# ) #first paired end read
    #fastq2=$( echo $1 | cut -f 2 -d \# ) #second paired end read
    prefix=$( echo $1 | cut -f 2 -d \# ) #prefix for the output sam file
    genome=$( echo $1 | cut -f 3 -d \# ) #mapping read to this genome file
    work_dir=$( echo $1 | cut -f 4 -d \# ) #working directory
    geno_dir=$( echo $1 | cut -f 5 -d \# ) #genome directory

    read1=${work_dir}/reads/${fastq1}
    #read2=${work_dir}/reads/${fastq2}
    geno_path=${geno_dir}/${genome}
    out_sam=${work_dir}/mapped/${prefix}_mappedto${genome//.fa*/}.sam
    out_read=${work_dir}/reads/${prefix}_ncRNAfiltered.fq
	## DOUBLE-CHECK EVERYTHING IS ALL READY TO GO
    echo "The command line input was this $input"
    echo "first read file: $fastq1"
    echo "output sam file:$out_sam "
    echo "Mapping to this $genome"
    echo "output unmapped reads: $out_read"
    bowtie -v 3 -k 1 --best -S -p 6 --un $out_read -x $geno_path $read1 $out_sam

### SOMEWHERE HERE MAKE THE INDICES FOR BOTH GENOMES
### Example: bowtie2-build reference.genome.fasta index_name
}
export -f runMapping_ncRNA_filter
### USAGE ###
### runMapping DBCC001A1_R1#DBCC01A1_R2#DBCC01A1#mappedtodmel
### Note: Do not include the .fq.gz or .fastq.gz extension...
### It is assumed the reads are .fq.gz extension. Otherwise change it in the function

### ADVANCED USAGE ###
### Map N number of samples at the same time across multiple cores using GNU Parallel
### BE CAREFUL AND UNDERSTAND/ESTIMATE HOW MANY CORES YOU USE AT A TIME
### Install GNU Parallel and export to PATH or .bash_profile
### parallel -j N runMapping ::: DBCC001A1_R1#DBCC01A1_R2#DBCC01A1#mappedtodmel DBCC001A1_R1#DBCC01A1_R2#DBCC01A1#mappedtodpse .... Nth sample

### EXAMPLE RUN ####
#parallel -j 2 runMapping :::DBCC035B2_36_S58_L008_R1_001_val_1#DBCC035B2_36_S58_L008_R2_001_val#embryo_XX_1_input#mappedtodmel DBCC036L_S36_L007_R1_001_val_1#DBCC036L_S36_L007_R2_001_val_2#embryo_XX_1_ChIP#mappedtodmel
# ---- end of run_mapping_ncRNA_filter.sh ----
#files=($(ls ../processed/reads/ | grep fq.gz | grep -v lengthfiltered))
#geno_dir=../../reference/genomes
geno_dir=../../reference/srna_filters
meta_dir=../../reference/metadata
work_dir=..
files=($(awk 'NR>1 {print $1}' ${meta_dir}/srnaseq_metadata.tsv))
j=$((${#files[@]}-1))
#genome=tcas_dmel_hybrid_genome.fasta
#genome=dmir_dmel_hybrid_genome.fasta
#genome=dpse_dmel_hybrid_genome.fasta
#genome=($(yes tcas_dmel_hybrid_genome.fasta | head -18 | xargs) \
#	$(yes tcon_dmel_hybrid_genome.fasta | head -18 | xargs) )

#genome=nasuta_group_consesus_repeat.fasta
#genomes=(dalbomicans_03.fasta dalbomicans_03.fasta \
#	 dalbomicans_03.fasta dalbomicans_03.fasta \
#	 dkepuluana_03.fasta dkepuluana_03.fasta \
#	 dkepuluana_03.fasta dkepuluana_03.fasta \
#	 dnasuta_00.fasta dnasuta_00.fasta \
#	 dnasuta_00.fasta dnasuta_00.fasta \
#	 dpallidifrons_PN175.fasta dpallidifrons_PN175.fasta \
#	 dpallidifrons_PN175.fasta dpallidifrons_PN175.fasta \
#	 dsulfurigaster_01.fasta dsulfurigaster_01.fasta \
#	 dsulfurigaster_01.fasta dsulfurigaster_01.fasta)
genomes=($(awk 'NR>1 {print $9}' ${meta_dir}/srnaseq_metadata.tsv))
inpt_all=()
for i in $(seq 0 $j)
do
    file=($(ls ${work_dir}/reads | grep fq.gz | grep R1 | grep -v trimming | grep -v length | grep ${files[$i]}))
    #genome=${genomes[$i]}
    genome=dvir_ncRNA.fasta
    fasta1=${file}
    prefix=${file//_S*gz/}
    inpt=${fasta1}#${prefix}#${genome}#${work_dir}#${geno_dir}
    echo ""
    echo "genome:${genome}"
    echo "inpt:$inpt"
    echo "fasta1:$fasta1"
    echo "prefix:$prefix"
    inpt_all+=($inpt)
    #runMapping_ncRNA_filter $inpt
done

parallel -j 24 runMapping_ncRNA_filter ::: ${inpt_all[@]}

