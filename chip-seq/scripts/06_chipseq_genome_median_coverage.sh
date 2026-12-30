#!/bin/bash
#SBATCH --job-name=med_cov_chipseq
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# Median autosomal coverage of each ChIP and input library (20kb windows), used to normalize enrichment (07)

# ----------------------------------------------------
# 1. Global Directories & Parameters (Relative paths from chip-seq/scripts/)
# ----------------------------------------------------
med_cov="../../scripts/helper_scripts/get_med_cov.R"
cov_dir="../processed/genome_coverage/20kb"
out_dir="../processed/genome_coverage"

WIN_LABEL="20kb"

# Autosomes used for the median coverage (same names in all five genomes)
chr="Muller_B,Muller_DC,Muller_E,Muller_F"

out_file="${out_dir}/nasuta_group_tes_ova_chip_median_cov_${WIN_LABEL}.txt"

# ----------------------------------------------------
# 2. Median Coverage
# ----------------------------------------------------
files=$(ls ${cov_dir}/*_${WIN_LABEL}_sorted_meancov.bed | paste -sd ",")

echo "Files: ${files}"
echo "Autosomes: ${chr}"
echo "Output: ${out_file}"

Rscript "$med_cov" --files "$files" --chr "$chr" --out "$out_file"

echo "Median coverage table saved to $out_file."
