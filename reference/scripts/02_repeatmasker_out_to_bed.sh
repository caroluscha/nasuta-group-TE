#!/bin/bash
#SBATCH --job-name=rpmsk2bed
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=1
#SBATCH --time=2:00:00

set -euo pipefail

# Convert RepeatMasker .out files to BED (BEDOPS convert2bed)
# Run from reference/scripts/
# Input:  ../annotations/<genome>.RM/<genome>.fasta.out      (01_repeatmask_genomes.sh)
# Output: ../annotations/<genome>.RM/<genome>.fasta.out.bed

anno_dir="../annotations"
genomes=(dalbomicans_03 dnasuta_00 dkepuluana_03 dsulfurigaster_01 dpallidifrons_PN175)

for genome in "${genomes[@]}"; do
    rpmsk_path="${anno_dir}/${genome}.RM/${genome}.fasta.out"
    out_bed_path="${anno_dir}/${genome}.RM/${genome}.fasta.out.bed"

    if [[ ! -s "$rpmsk_path" ]]; then
        echo "ERROR: RepeatMasker output not found or empty: $rpmsk_path" >&2
        exit 1
    fi

    echo "Repeatmask input: $rpmsk_path"
    echo "Bed output: $out_bed_path"

    convert2bed --input=rmsk < "${rpmsk_path}" | cut -f1-15 > "$out_bed_path"
done
