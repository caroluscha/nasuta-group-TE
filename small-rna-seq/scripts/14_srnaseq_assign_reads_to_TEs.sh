#!/bin/bash
# Assign reads to TEs/genes and project them onto TE consensus coordinates
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/project_TE_to_consensus.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=TE_reads_coor_proj
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

set -euo pipefail

# --- CONFIG ---
reads_dir="../processed/subcounts/size_distr"
anno_dir="../../reference/annotations"
# --------------

shopt -s nullglob
te_files=( "${reads_dir}"/*_mappedto*_23_30bp_filtered_TE_assigned_reads_23_30bp.txt )

if [[ ${#te_files[@]} -eq 0 ]]; then
  echo "No matching filtered TE-assigned files found in ${reads_dir}" >&2
  exit 0
fi

for f in "${te_files[@]}"; do
  bname="$(basename "$f")"

  if [[ "$bname" =~ mappedto(.+)_23_30bp_filtered_TE_assigned_reads_23_30bp\.txt$ ]]; then
    genome_base="${BASH_REMATCH[1]}"
  else
    echo "WARN: could not parse genome from filename: ${bname} (skipping)" >&2
    continue
  fi

  gff_path="${anno_dir}/${genome_base}.fasta.out.gff"
  if [[ ! -s "$gff_path" ]]; then
    echo "WARN: GFF not found: ${gff_path} (skipping ${bname})" >&2
    continue
  fi

  # --- OUTPUT NAME (exact suffix): ..._TE_assigned_reads_23_30bp_consensus.txt
  # OLD: proj="${f%.txt}_consensus.txt"
  proj="${f/%_TE_assigned_reads_23_30bp.txt/_TE_assigned_reads_23_30bp_consensus.txt}"

  # if [[ -s "$proj" && "$proj" -nt "$f" ]]; then
  #   echo "Up-to-date: ${bname}"
  #   continue
  # fi

  gff_sorted="${gff_path%.gff}.sorted.gff"
  if [[ ! -s "$gff_sorted" || "$gff_sorted" -ot "$gff_path" ]]; then
    echo "Sorting GFF -> $(basename "$gff_sorted")"
    grep -P '\tRepeatMasker\t' "$gff_path" | LC_ALL=C sort -k1,1 -k4,4n > "$gff_sorted"
    # If -P is unavailable on your cluster, use:
    # awk -F'\t' '$3=="RepeatMasker"' "$gff_path" | LC_ALL=C sort -k1,1 -k4,4n > "$gff_sorted"
  fi

  echo "Projecting ${bname} -> $(basename "$proj")  (GFF: $(basename "$gff_sorted"))"
  echo -e "TE_name\tcons_pos0\tte_rel_strand\tread_id" > "$proj"

  { tail -n +2 "$f" | LC_ALL=C sort -k1,1 -k2,2n; } \
    | bedtools intersect -sorted -a stdin -b "$gff_sorted" -wa -wb \
    | awk 'BEGIN{FS=OFS="\t"}
           function max(a,b){return a>b?a:b}
           function min(a,b){return a<b?a:b}
           {
             # A (1..7): chr start end read_strand read_id TE_name TE_strand
             a_chr=$1; a_start=$2; a_end=$3; read_str=$4; read_id=$5; te_name=$6;

             # B (8..16): seq src type gff_start gff_end score b_strand phase attr
             gff_start=$11; gff_end=$12; b_strand=$14; attr=$16;

             # Parse Target=NAME cs ce
             name=""; cs=""; ce="";
             if (!match(attr, /Target[ =]+"?([^" ;]+)"?[ \t]+([0-9]+)[ \t]+([0-9]+)/, m)) next;
             n=m[1]; cs=m[2]; ce=m[3];

             # Normalize Motif:NAME -> NAME
             split(n, parts, ":"); if (length(parts)>1) n=parts[length(parts)];

             # Require exact family match (adjust here if you later normalize names)
             if (n != te_name) next;

             # Skip unstranded copies
             if (b_strand!="+" && b_strand!="-") next;

             # 5′ position of read in BED 0-based
             fivep = (read_str=="+") ? a_start : (a_end-1);

             # TE copy BED coords (from GFF 1-based inclusive)
             b_start0 = gff_start - 1; b_end0 = gff_end;

             # Ensure cs0 <= ce0 regardless of Target order
             if (cs <= ce) { cs0 = cs - 1; ce0 = ce; } else { cs0 = ce - 1; ce0 = cs; }

             # Genomic overlap with this RM row (BED)
             ov = min(a_end, b_end0) - max(a_start, b_start0);
             if (ov <= 0) next;

             # Offset of read 5′ within the copy (respect copy strand)
             if (b_strand == "+") offset = fivep - b_start0;
             else                 offset = (b_end0 - 1) - fivep;

             len_copy = b_end0 - b_start0;
             if (offset < 0 || offset >= len_copy) next;  # 5′ must be inside the copy

             # Map to consensus (+) orientation
             if (b_strand == "+") cons_pos0 = cs0 + offset;
             else                 cons_pos0 = (ce0 - 1) - offset;

             # Read strand relative to consensus
             te_rel = (read_str == b_strand) ? "+" : "-";

             # Keep MAX overlap per (read_id, te_name)
             k = read_id OFS te_name;
             if (!(k in best_ov) || ov > best_ov[k]) {
               best_ov[k]  = ov;
               best_row[k] = te_name OFS cons_pos0 OFS te_rel OFS read_id;
             }
           }
           END {
             kept = 0;
             for (k in best_row) {
               print best_row[k];
               kept++;
             }
             # One-line summary to STDERR
             printf("#KEPT\t%d\n", kept) > "/dev/stderr";
           }' >> "$proj"
done

echo "Done."
