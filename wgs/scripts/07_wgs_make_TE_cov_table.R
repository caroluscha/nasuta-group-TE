# Normalize TE consensus coverage by median genome coverage
# Run from wgs/scripts/:  Rscript 07_wgs_make_TE_cov_table.R
# Output: one table of log2(TE mean coverage / median autosomal coverage) and one without log2,
#         with a row per TE and a column per species_tissue (e.g. alb_ova, alb_tes)

library(data.table)
library(dplyr)

### Directories (Relative paths from wgs/scripts/) ###
tables_dir <- "../../reference/tables/"
metadata_dir <- "../../reference/metadata/"
TE_cov_dir <- "../processed/te_coverage/"
med_cov_dir <- "../processed/genome_coverage/"

### File names ###
med_cov_file <- "nasuta_group_gDNA_median_cov_20kb.txt"
TE_cov_files <- list.files(path = TE_cov_dir, pattern = "_wholeTE_sorted_meancov.bed")
gDNA_meta_file <- "wgs_metadata.tsv"
out_name <- "nasuta_group_TE_gcov.txt"
out_name_nolog <- sub(".txt","_nolog.txt", out_name)

dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)

### Open files ###
med_cov_tab <- fread(paste0(med_cov_dir, med_cov_file))
metadata <- fread(paste0(metadata_dir, gDNA_meta_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")

TE_list <- fread(paste0(TE_cov_dir, TE_cov_files[1]))[[1]] %>% sub(pattern = "#.*", replacement = "")
TE_cov_tab_all <- data.table(TE = TE_list)
TE_cov_tab_all_nolog <- data.table(TE = TE_list)
for (speci in species) {
  for (tiss in c("ova", "tes")) {
  lib_name <- metadata[spec == speci & tis == tiss][[1]]
  TE_cov_file <- grep(x = TE_cov_files, pattern = lib_name, value = T)
  TE_cov <- fread(paste0(TE_cov_dir, TE_cov_file))
  med_cov <- med_cov_tab[grepl(lib_name, file), median_cov]   # median coverage for this library
  spec_tis <- paste0(speci, "_", tiss)
  norm_TE_cov <- log2(TE_cov[[4]] / med_cov)
  norm_TE_cov_nolog <- TE_cov[[4]] / med_cov
  TE_cov_tab_all[,(spec_tis) := norm_TE_cov]
  TE_cov_tab_all_nolog[,(spec_tis) := norm_TE_cov_nolog]
  }
}

fwrite(TE_cov_tab_all, file = paste0(tables_dir, out_name), col.names = T, row.names = F, quote = F, sep = "\t")
fwrite(TE_cov_tab_all_nolog, file = paste0(tables_dir, out_name_nolog), col.names = T, row.names = F, quote = F, sep = "\t")
