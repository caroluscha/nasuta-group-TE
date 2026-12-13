# Make the TE list from the TE consensus library index
# Splits each consensus name (TE#Class/Family, e.g. Pi.r5-3867#LTR/Gypsy) into TE, Class and Family
# and adds the consensus length from the .fai
# Run from reference/scripts/:  Rscript make_TE_list.R
# Input:  ../te_consensus/nasuta_group_consesus_repeat.fasta.fai   (samtools faidx, wgs/scripts/02_wgs_prep_references.sh)
# Output: ../te_consensus/nasuta_group_consesus_repeat_list.txt    (no header; columns: TE, Class, Family, Length)

library(dplyr)
library(data.table)
library(stringr)

###directories (Relative paths from reference/scripts/)
TE_list_dir <- "../te_consensus/"

###file names
TE_list_fai <- "nasuta_group_consesus_repeat.fasta.fai"
TE_list_out <- "nasuta_group_consesus_repeat_list.txt"

if (!file.exists(paste0(TE_list_dir, TE_list_fai))) {
  stop("Missing ", TE_list_fai, ". Index the TE consensus first (samtools faidx, wgs/scripts/02_wgs_prep_references.sh)")
}

TE_fai <- fread(paste0(TE_list_dir, TE_list_fai))

# split TE#Class/Family into columns (Family is empty when there is none, e.g. As.r5-17939#Unknown)
TE1 <- str_split(TE_fai$V1, "#|/") %>% transpose() %>% as.data.frame()

TE_list <- cbind(TE1, TE_fai[[2]])

fwrite(x = TE_list, file = paste0(TE_list_dir, TE_list_out), col.names = F, row.names = F, quote = F, sep = "\t")
