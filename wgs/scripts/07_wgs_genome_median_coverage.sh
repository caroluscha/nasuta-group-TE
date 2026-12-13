#!/bin/bash
#SBATCH --job-name=med_cov_wgs
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories & Parameters (Relative paths from wgs/scripts/)
# ----------------------------------------------------
med_cov="../../scripts/helper_scripts/get_med_cov.R"
cov_dir="../processed/genome_coverage"
out_dir="../processed/genome_coverage"

WIN_LABEL="20kb"

# Autosomes used for the median genome coverage (same names in all five genomes)
chr="Muller_B,Muller_DC,Muller_E,Muller_F"
# X chromosome
xchr="Muller_A"

out_file="${out_dir}/nasuta_group_gDNA_median_cov_${WIN_LABEL}.txt"

# ----------------------------------------------------
# 2. Median Genome Coverage
# ----------------------------------------------------
# Coverage files from 06_wgs_genome_mean_coverage.sh, comma separated
files=$(ls ${cov_dir}/*_${WIN_LABEL}_sorted_meancov.bed | paste -sd ",")

echo "Files: ${files}"
echo "Autosomes: ${chr}"
echo "X: ${xchr}"
echo "Output: ${out_file}"

Rscript "$med_cov" --files "$files" --chr "$chr" --xchr "$xchr" --out "$out_file"

echo "Median genome coverage table saved to $out_file."
