#!/bin/bash
# Map ncRNA-filtered reads to each species genome (bowtie -v 1 -k 1 --best)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/runMapping_sRNA_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=map
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

#single read mapping
#runMapping FASTQ1#FASTQ2#PREFIX#GENOMEFILE#WORKINGDIRECTORY#GENOMEDIRECTORY
# ---- merged from helper script run_mapping_sRNA.sh ----
#

#modified for single reads

runMapping_sRNA () {

    input=$1
    fastq1=$( echo $1 | cut -f 1 -d \# ) #single end read
    prefix=$( echo $1 | cut -f 2 -d \# ) #prefix for the output bam file
    genome=$( echo $1 | cut -f 3 -d \# ) #mapping read to this genome file
    work_dir=$( echo $1 | cut -f 4 -d \# ) #working directory
    geno_dir=$( echo $1 | cut -f 5 -d \# ) #genome directory
    unmapped_reads=$( echo $1 | cut -f 6 -d \# ) #file name of unmapped reads

    reads_dir="$work_dir/reads"
    mapped_dir="$work_dir/mapped"
    mkdir -p "$reads_dir" "$mapped_dir"

    read1="$reads_dir/${fastq1}"
    unmapped_path="$reads_dir/$unmapped_reads"

    geno_path="${geno_dir}/${genome}"
    out_bam="$mapped_dir/${prefix}_mappedto${genome%.fa*}.sorted.bam"
    temp_prefix="$mapped_dir/${prefix}_mappedto${genome%.fa*}_tmp"

    threads="${SLURM_CPUS_PER_TASK:-4}"

    [[ -s "$read1" ]] || { echo "ERROR: read file not found or empty: $read1" >&2; exit 1; }

    if [[ ! -s "${geno_path}.1.ebwt" && ! -s "${geno_path}.1.ebwtl" ]]; then
        echo "ERROR: bowtie index not found: $geno_path" >&2
        exit 1
    fi

    command -v bowtie >/dev/null 2>&1 || { echo "ERROR: bowtie not found in PATH" >&2; exit 1; }
    command -v samtools >/dev/null 2>&1 || { echo "ERROR: samtools not found in PATH" >&2; exit 1; }

    [[ -w "$mapped_dir" ]] || { echo "ERROR: cannot write to $mapped_dir" >&2; exit 1; }

	 ## DOUBLE-CHECK EVERYTHING IS ALL READY TO GO
    echo "Full input string:   $input"
    echo "Read file (fastq1):  $fastq1"
    echo "Prefix:              $prefix"
    echo "Genome index:        $genome"
    echo "Work dir:            $work_dir"
    echo "Genome dir:          $geno_dir"
    echo "Reads dir:           $reads_dir"
    echo "Mapped dir:          $mapped_dir"
    echo "Read1 full path:     $read1"
    echo "Unmapped output:     $unmapped_path"
    echo "Genome index path:   $geno_path"
    echo "Sorted BAM output:   $out_bam"
    echo "Temp prefix:         $temp_prefix"
    echo "Threads:             $threads"

    bowtie -v 1 -k 1 --best -p "$threads" --un "$unmapped_path" -x "$geno_path" "$read1" -S \
    | samtools sort -@ $threads -T $temp_prefix -o "$out_bam"

}
export -f runMapping_sRNA
# ---- end of run_mapping_sRNA.sh ----
#files=($(ls ../processed/reads/ | grep fq.gz | grep -v lengthfiltered))
geno_dir=../../reference/genomes
meta_dir=../../reference/metadata
work_dir=..
files=($(awk 'NR>1 {print $1}' ${meta_dir}/srnaseq_metadata.tsv))
j=$((${#files[@]}-1))

genomes=($(awk 'NR>1 {print $9}' ${meta_dir}/srnaseq_metadata.tsv))
inpt_all=()
for i in $(seq 0 $j)
do
    file=($(ls ${work_dir}/reads | grep .fq | grep -v fq.gz | grep ncRNAfiltered.fq | grep -v trimming | grep -v length | grep ${files[$i]}))
    genome=${genomes[$i]}
    #genome=nasuta_group_consesus_repeat.fasta
    fasta1=${file}
    #prefix=${file/_S*.fq.gz/}
    prefix="${file/.fq/}"
    unmapped=${prefix}_unmapped.fq
    inpt=${fasta1}#${prefix}#${genome}#${work_dir}#${geno_dir}#${unmapped}
    echo ""
    echo "${files[$i]}"
    echo "genome: ${genome}"
    echo "inpt: $inpt"
    echo "fasta1: $fasta1"
    echo "prefix: $prefix"
    echo "unmapped reads: $unmapped"
    inpt_all+=($inpt)
    runMapping_sRNA $inpt
done

#parallel -j 4 runMapping_sRNA ::: ${inpt_all[@]}

