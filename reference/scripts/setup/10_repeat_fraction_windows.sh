#!/bin/bash
#SBATCH --job-name=repeatfrac
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# Fraction of each 20kb genome window covered by RepeatMasker repeats (column 7 = fraction covered)  (from frac_repeatmasked_20kb.sh)
# Used for the repeat density track and high/low repeat windows in Figure 2A/B
# Run from reference/scripts/setup/
# Inputs:  ../../genomes/<genome>_20kb.bed                          (09_make_windows.sh)
#          ../../annotations/<genome>.RM/<genome>.fasta.out.bed      (07_make_repeat_annotations.R)
# Output:  ../../annotations/<genome>_20kb_repeatfrac.bed

geno_dir="../../genomes"
anno_dir="../../annotations"
GENOMES=(dalbomicans_03 dkepuluana_03 dnasuta_00 dpallidifrons_PN175 dsulfurigaster_01)

for genome in "${GENOMES[@]}"; do
    windows="${geno_dir}/${genome}_20kb.bed"
    rep_bed="${anno_dir}/${genome}.RM/${genome}.fasta.out.bed"
    out_file="${anno_dir}/${genome}_20kb_repeatfrac.bed"

    echo "genome windows: $windows"
    echo "repeat bed: $rep_bed"
    echo "output file: $out_file"

    bedtools coverage -a "$windows" -b "$rep_bed" > "$out_file"
done
