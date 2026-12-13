#!/bin/bash
# Mean coverage per miRNA (wholeseq windows)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/runCoverageMean_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

### usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY
# ---- merged from helper script run_coverage_mean.sh ----
# general use for mapping reads
#bedtools v2.30.0

# Stop the whole script on CTRL+C
int_handler()
{
    echo "Interrupted."
    # Kill the parent process of the script.
    kill $PPID
    exit 1
}
trap 'int_handler' INT

runCoverageMean () {

    ## usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY
    input=$1
    bam_in=$( echo $1 | cut -f 1 -d '#') ## input sorted bam file
    win_file=$( echo $1 | cut -f 2 -d '#') ## bed window file
    win_size=$( echo $1 | cut -f 3 -d '#') ## window size used to make output directory and file. ie 10kb, 1bp, 100bp, wholerepeat
    work_dir=$( echo $1 | cut -f 4 -d '#') ## working directory
    geno_dir=$( echo $1 | cut -f 5 -d '#') ## genome directory
    geno_fai=$( echo $1 | cut -f 6 -d '#') ## genome faidx file for -sorted option
    bam_dir=$(echo $1 | cut -f 7 -d '#')

    mkdir -p ${work_dir}/counts
    mkdir -p ${work_dir}/counts/${win_size}

    out_dir=${work_dir}/counts/${win_size} ##bed file output directory
    inBam=${bam_dir}/${bam_in} ## input bam file path
    outBed=${out_dir}/${bam_in//.sorted.bam/}.${win_size}.temp_meancov.bed ## temp output file and path
    sortedBed=${out_dir}/${bam_in//.sorted.bam/}_${win_size}_sorted_meancov.bed ## final sorted output bed path
    windows=${geno_dir}/${win_file} ## genome window file path
    fai=${geno_dir}/${geno_fai} ## genome fai file path

    #Do the double-check to make sure everything is named correctly and directs OK
    echo "Making counts for this bam file: $inBam"
    echo "Using this window: $windows"
    echo "The output file will be named: $outBed"
    echo "The sorted file will be named: $sortedBed"

    echo ""
    echo ""

    # compute the counts for each bam file
    bedtools coverage -g $fai -a $windows -b $inBam -mean -sorted > $outBed
    sort -k1,1 -k2,2n $outBed > $sortedBed
    rm $outBed

}
export -f runCoverageMean

### USAGE ###
### sample_name_type.mappedtospecies.sorted.bam#windowSizeInKb
### runCounts adult_XO_rep1_input.mappedtodmel.sorted.bam#5

### ADVANCED USAGE ###
### Use GNU Parallel to get counts of N samples at a time on multiple cores
### parallel -j N runCounts ::: list of samples
### Do not exceed # of cores on the node. i.e. N < available CPUs

#example run
#parallel -j 4 runCounts ::: adult_XXY_2_input.mappedtodmel.sorted.bam#5 adult_XYY_1_input.mappedtodpse.sorted.bam#5 adult_XXY_2_input.mappedtodmel.sorted.bam#10 adult_XYY_1_input.mappedtodpse.sorted.bam#10
# ---- end of run_coverage_mean.sh ----
bam_dir=../processed/mapped
work_dir=..
geno_dir=../../reference/srna_filters
sorted_bam=($(ls ${bam_dir} | grep sorted.bam | grep -v length | grep dvir_miRNA))
#win_sizes=(1bp 20kb)
win_size=wholeseq
j=$((${#sorted_bam[@]}-1))
inpt_all=()
k=$((${#win_sizes[@]}-1))
#for h in $(seq 0 $k)
#do
    #win_size=${win_sizes[$h]}
    for i in $(seq 0 $j)
    do
	bam=${sorted_bam[$i]}
	win1=${bam//*mappedto/}
	win2=${win1//.sorted.bam/}
	win_file=$(ls $geno_dir | grep $win2 | grep ${win_size}.bed)
	geno_fai=$(ls $geno_dir | grep $win2 | grep .fai)
	inpt=${bam}#${win_file}#${win_size}#${work_dir}#${geno_dir}#${geno_fai}
	echo $inpt
	echo $work_dir
	echo $win1
	echo $win2
	echo $win_file
	inpt_all+=($inpt)
	#runCoverageMean $inpt
    done
#done

parallel -j 4 runCoverageMean ::: ${inpt_all[@]}

