# Make tables of H3K9me3 / H3 enrichment over each TE consensus: per replicate and per sample average
# Run from chip-seq/scripts/:  Rscript 09_chipseq_make_TE_enrich_table.R
# Inputs:  ../processed/enrich/wholeTE/*.enrich                    (08_chipseq_calc_enrichment.sh)
#          ../../reference/metadata/chipseq_metadata.tsv
#          ../../reference/te_consensus/nasuta_group_consesus_repeat_list.txt (reference/scripts/make_TE_list.R)
# Outputs in ../../reference/tables/:
#          nasuta_group_all_TE_no044_chip_enrich_avg.txt    sample averages (e.g. alb_ova_H3K9me3)
#          nasuta_group_all_TE_no044_chip_enrich_reps.txt   replicates (e.g. alb_ova_H3K9me3_rep1)

library(dplyr)
library(data.table)

### Directories (Relative paths from chip-seq/scripts/) ###
win <- "wholeTE"
enrich_files_dir <- paste0("../processed/enrich/",win,"/")
chip_meta_dir <- "../../reference/metadata/"
TE_list_dir <- "../../reference/te_consensus/"
output_dir <- "../../reference/tables/"

### File names ###
enrich_files_all <- list.files(path = enrich_files_dir ,pattern = ".enrich")
chip_meta_file <- "chipseq_metadata.tsv"
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
out_avg_file <- paste0("nasuta_group_","all_TE","_no044_chip_enrich_avg.txt")
out_reps_file <- paste0("nasuta_group_", "all_TE","_no044_chip_enrich_reps.txt")

### Check for the TE list ###
if (!file.exists(paste0(TE_list_dir, TE_list_file))) {
  stop("Missing TE list. Make it first with: Rscript ../../reference/scripts/make_TE_list.R")
}

### Open files ###
TE_list <- fread(file = paste0(TE_list_dir, TE_list_file))
meta_chip_all <- fread(file = paste0(chip_meta_dir, chip_meta_file))
# libraries from the DBCC044 batch were left out
meta_chip_all <- meta_chip_all[!grepl("DBCC044", meta_chip_all$Chip_ID)]

chip_samples <- unique(meta_chip_all$sample)
enrich_reps <- data.table(TE = TE_list$V1)
enrich_avg <- data.table(TE = TE_list$V1)

for (i in seq_along(chip_samples)) {
  spec_tis_chip <- chip_samples[i]
  print(spec_tis_chip)
  meta_spec_tis <- meta_chip_all %>% filter(sample == spec_tis_chip)
  enrich_spec_tis <- data.table()
  for (j in seq_along(meta_spec_tis$Chip_ID)) {
    enrich_library <- meta_spec_tis$Chip_ID[j]
    enrich_file <- grep(enrich_library,enrich_files_all, value = T )
    # columns: TE, start, end, enrichment; TE names are trimmed at "#" to match the TE list
    enrich_tab <- fread(paste0(enrich_files_dir,enrich_file)) %>%
      mutate(V1 = sub("#.*", "", V1)) %>%
      filter(V1 %in% TE_list$V1)
    TE_leftover <- setdiff(TE_list$V1, enrich_tab$V1)
    if (length(TE_leftover) == 0) {
      enrich_tab <- enrich_tab[match(TE_list$V1, enrich_tab$V1),]
      print("no missing TEs")
    } else {
      # TEs with no enrichment value are set to 0
      TE_leftover_tab <- data.table(V1 = TE_leftover, V2 = 0, V3 = 0, V4 = 0)
      enrich_tab <- rbind(enrich_tab,TE_leftover_tab )
      enrich_tab <- enrich_tab[match(TE_list$V1, enrich_tab$V1),]
      print("missing TEs added")
    }
    rep_name <- meta_spec_tis$rep_name[j]
    enrich_reps[,paste(rep_name) := enrich_tab$V4]
    enrich_spec_tis[,paste0("enr",j) := enrich_tab$V4]
  }
  enrich_avg[,(spec_tis_chip):= rowMeans(enrich_spec_tis)]
}

fwrite(x = enrich_avg, file = paste0(output_dir,out_avg_file), quote = F, row.names = F, col.names = T, sep = "\t")
fwrite(x = enrich_reps, file = paste0(output_dir,out_reps_file), quote = F, row.names = F, col.names = T, sep = "\t")
