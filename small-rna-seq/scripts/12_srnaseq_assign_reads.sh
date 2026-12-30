#!/bin/bash
#SBATCH --job-name=assign_reads_srnaseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

# Assign genome-mapped small RNA reads to TEs > other repeats > genes (each read counted once, in that order),
# and write read length distributions per feature (Figure 3A, Table 2) and the 23-30 nt TE/gene read tables
# used for ping-pong (14-16). From the original intersect_sbatch.sh (same commands).
# Inputs:  ../processed/read_beds/<library>_ncRNAfiltered_mappedto<genome>.bed                 (11_srnaseq_bam_to_bed.sh)
#          ../../reference/annotations/<genome>.fasta.out_TE_only.bed                    (reference/scripts/setup/07)
#          ../../reference/annotations/<genome>.fasta.out_other_repeats_noTE.bed         (reference/scripts/setup/07)
#          ../../reference/annotations/<genome>_gene.bed                                 (reference/scripts/setup/06)
# Outputs in ../processed/read_feature_assignment/, per library (<base> = <library>_ncRNAfiltered_mappedto<genome>):
#          <base>_TE / _other_repeat / _gene / _unassigned _read_len_distrib.txt   (length, read count; 18-50 nt)
#          <base>_assigned_reads.txt                                                (IDs of assigned reads)
#          <base>_TE_assigned_reads_23_30bp.txt, <base>_gene_assigned_reads_23_30bp.txt, <base>_all_reads_23_30bp.txt

bam_dir="../processed/read_beds"                  # BED files of genome-mapped reads (name kept from the original)
anno_dir="../../reference/annotations"
out_dir="../processed/read_feature_assignment"
mkdir -p "$out_dir"

summarize_read_lengths() {
    local min_size=18
    local max_size=50
    local pp_min_size=23
    local pp_max_size=30
    local file=$( echo $1 | cut -f 1 -d \# )
    local bam_dir=$( echo $1 | cut -f 2 -d \# )
    local anno_dir=$( echo $1 | cut -f 3 -d \# )
    local out_dir=$( echo $1 | cut -f 4 -d \# )
    local species=$( echo $1 | cut -f 5 -d \# )
    local basename="${file/.bed/}"
    local TE_anno="${species}.fasta.out_TE_only.bed"
    local gene_anno="${species}_gene.bed"
    local repeat_anno="${species}.fasta.out_other_repeats_noTE.bed"
    echo ""
    echo "basename: $basename"
    echo "species: $species"
    echo "TE annotation file: $TE_anno"
    echo "Gene annotation file: $gene_anno"
    echo "Other repeats annotation file: $repeat_anno"
    if [[ ! -s "${anno_dir}/${TE_anno}" ]]; then echo "Missing TE annotation for $species"; return 1; fi
    if [[ ! -s "${anno_dir}/${gene_anno}" ]]; then echo "Missing gene annotation for $species"; return 1; fi
    if [[ ! -s "${anno_dir}/${repeat_anno}" ]]; then echo "Missing repeat annotation for $species"; return 1; fi
    te_reads=$(mktemp)
    repeat_reads=$(mktemp)
    gene_reads=$(mktemp)
    bedtools intersect -a "${bam_dir}/${file}" -b "${anno_dir}/${TE_anno}" -wa -u > "$te_reads"
    bedtools intersect -a "${bam_dir}/${file}" -b "${anno_dir}/${repeat_anno}" -wa -u | \
        bedtools intersect -a - -b "$te_reads" -v > "$repeat_reads"
    bedtools intersect -a "${bam_dir}/${file}" -b "${anno_dir}/${gene_anno}" -wa -u | \
        bedtools intersect -a - -b "$te_reads" -v | \
        bedtools intersect -a - -b "$repeat_reads" -v > "$gene_reads"
    local te_file="${out_dir}/${basename}_TE_read_len_distrib.txt"
    awk '{len=$3-$2} {a[len]++} END {for (l in a) print l, a[l]}' "$te_reads" > "$te_file"
    awk -v s=$min_size -v e=$max_size 'BEGIN{for(i=s;i<=e;i++) a[i]=0} {a[$1]=$2} END{for(i=s;i<=e;i++) print i, a[i]}' "$te_file" > "${te_file}.tmp" && mv "${te_file}.tmp" "$te_file"
    local rep_file="${out_dir}/${basename}_other_repeat_read_len_distrib.txt"
    awk '{len=$3-$2} {a[len]++} END {for (l in a) print l, a[l]}' "$repeat_reads" > "$rep_file"
    awk -v s=$min_size -v e=$max_size 'BEGIN{for(i=s;i<=e;i++) a[i]=0} {a[$1]=$2} END{for(i=s;i<=e;i++) print i, a[i]}' "$rep_file" > "${rep_file}.tmp" && mv "${rep_file}.tmp" "$rep_file"
    local gene_file="${out_dir}/${basename}_gene_read_len_distrib.txt"
    awk '{len=$3-$2} {a[len]++} END {for (l in a) print l, a[l]}' "$gene_reads" > "$gene_file"
    awk -v s=$min_size -v e=$max_size 'BEGIN{for(i=s;i<=e;i++) a[i]=0} {a[$1]=$2} END{for(i=s;i<=e;i++) print i, a[i]}' "$gene_file" > "${gene_file}.tmp" && mv "${gene_file}.tmp" "$gene_file"
    cat "$te_reads" "$repeat_reads" "$gene_reads" | awk '{print $4}' | sort -u > "${out_dir}/${basename}_assigned_reads.txt"
    rm "$te_reads" "$repeat_reads" "$gene_reads"
    local unassigned_file="${out_dir}/${basename}_unassigned_read_len_distrib.txt"
    awk 'NR==FNR{a[$1]; next} !($4 in a)' "${out_dir}/${basename}_assigned_reads.txt" "${bam_dir}/${file}" | \
        awk '{len=$3-$2} {a[len]++} END {for (l in a) print l, a[l]}' > "$unassigned_file"
    awk -v s=$min_size -v e=$max_size 'BEGIN{for(i=s;i<=e;i++) a[i]=0} {a[$1]=$2} END{for(i=s;i<=e;i++) print i, a[i]}' "$unassigned_file" > "${unassigned_file}.tmp" && mv "${unassigned_file}.tmp" "$unassigned_file"
    echo -e "chr\tstart\tend\tread_strand\tread_id\tTE_name\tTE_strand" > "${out_dir}/${basename}_TE_assigned_reads_${pp_min_size}_${pp_max_size}bp.txt"
    bedtools intersect -a "${bam_dir}/${file}" -b "${anno_dir}/${TE_anno}" -wa -wb | \
        awk -v min=$pp_min_size -v max=$pp_max_size 'BEGIN{OFS="\t"} {len = $3 - $2; if(len >= min && len <= max) print $1, $2, $3, $6, $4, $10, $12}' >> "${out_dir}/${basename}_TE_assigned_reads_${pp_min_size}_${pp_max_size}bp.txt"
    echo -e "chr\tstart\tend\tread_strand\tread_id\tGene_name\tGene_strand" > "${out_dir}/${basename}_gene_assigned_reads_${pp_min_size}_${pp_max_size}bp.txt"
    bedtools intersect -a "${bam_dir}/${file}" -b "${anno_dir}/${gene_anno}" -wa -wb | \
        awk -v min=$pp_min_size -v max=$pp_max_size 'BEGIN{OFS="\t"} {len = $3 - $2; if(len >= min && len <= max) print $1, $2, $3, $6, $4, $10, $12}' >> "${out_dir}/${basename}_gene_assigned_reads_${pp_min_size}_${pp_max_size}bp.txt"
    echo -e "chr\tstart\tend\tread_strand\tread_id" > "${out_dir}/${basename}_all_reads_${pp_min_size}_${pp_max_size}bp.txt"
    awk -v min=$pp_min_size -v max=$pp_max_size '{
        len = $3 - $2
        if(len >= min && len <= max) print $1"\t"$2"\t"$3"\t"$6"\t"$4
    }' "${bam_dir}/${file}" >> "${out_dir}/${basename}_all_reads_${pp_min_size}_${pp_max_size}bp.txt"
}

export -f summarize_read_lengths

# every genome BED from 11; the genome (5th field) is taken from the file name
inpt_all=()
for bed in $(ls "$bam_dir" | grep "_ncRNAfiltered_mappedto.*\.bed$"); do
    genome=${bed##*_mappedto}
    genome=${genome%.bed}
    inpt_all+=("${bed}#${bam_dir}#${anno_dir}#${out_dir}#${genome}")
done

parallel -j 4 summarize_read_lengths ::: "${inpt_all[@]}"

echo "Read assignment done! Files saved to $out_dir."
