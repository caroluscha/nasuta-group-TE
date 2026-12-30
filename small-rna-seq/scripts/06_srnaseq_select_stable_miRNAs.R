# Pick stable microRNAs to normalize piRNA CPM (used by 09_srnaseq_calc_CPM_miRNA_norm.R)
# From the original miRNA_compare_and_norm.R (same filters and cutoffs; plots and unused code removed)
#   1. drop testis-biased microRNAs
#   2. per library: mean coverage / total microRNA reads * 1e6 + 0.01, log2
#   3. drop microRNAs at the pseudocount (no reads) in > 20% of libraries
#   4. keep microRNAs with variance across libraries <= 4
#   5. renormalize with those, average replicates, keep microRNAs whose testis - ovary log2 difference,
#      averaged over the 5 species, is between -1 and 1 (within 2-fold)
# Run from small-rna-seq/scripts/:  Rscript 06_srnaseq_select_stable_miRNAs.R
# Inputs:  ../processed/miRNA_coverage/*_wholeseq_sorted_counts.bed / _sorted_meancov.bed  (05_srnaseq_miRNA_counts_meancov.sh)
#          ../../reference/metadata/srnaseq_metadata.tsv
#          ../../reference/tables/testis_bias_miRNA_list.txt
# Output:  ../../reference/tables/stable_miRNAs_below_cutoff_for_piRNA_norm.tsv

library(data.table)
library(dplyr)

### Directories ###
counts_dir <- "../processed/miRNA_coverage/"
metadata_dir <- "../../reference/metadata/"
tables_dir <- "../../reference/tables/"

### File names ###
count_files <- list.files(path = counts_dir, pattern = "_sorted_counts.bed")
meancov_files <- list.files(path = counts_dir, pattern = "_sorted_meancov.bed")
metadata_file <- "srnaseq_metadata.tsv"
tes_bias_miRNA_list_file <- "testis_bias_miRNA_list.txt"

### Open files ###
metadata <- fread(paste0(metadata_dir, metadata_file))
tes_bias_miRNA <- fread(paste0(tables_dir, tes_bias_miRNA_list_file))[[1]]

### Define variables ###
miRNA_cov_tab_all <- fread(paste0(counts_dir, count_files[1]))[!V1 %in% tes_bias_miRNA, .(V1)]
miRNA_cov_avgs_all <- copy(miRNA_cov_tab_all)
miRNA_cov_tab_all2 <- copy(miRNA_cov_tab_all)
species <- c("alb", "nas", "kep", "sul", "pal")

### 1-2. Normalize microRNA coverage per library (testis-biased microRNAs removed) ###
for (i in seq_along(metadata$Library)) {
  lib <- metadata$Library[i]
  replicat <- paste0(metadata$Species_Tissue[i], "_", metadata$Replicate[i])
  count_file <- grep(pattern = lib, x = count_files, value = T)
  meancov_file <- grep(pattern = lib, x = meancov_files, value = T)
  counts_tab <- fread(paste0(counts_dir, count_file)) %>% filter(!V1 %in% tes_bias_miRNA)
  meancov_tab <- fread(paste0(counts_dir, meancov_file)) %>% filter(!V1 %in% tes_bias_miRNA)
  mapped_reads <- sum(counts_tab$V4)
  norm_cov <- meancov_tab$V4 / mapped_reads * 1e6 + 0.01
  miRNA_cov_tab_all[,(replicat) := log2(norm_cov)]
}
miRNA_cov_mat_all <- as.matrix(miRNA_cov_tab_all[,-1],rownames = miRNA_cov_tab_all[[1]])

### 3. Drop microRNAs with no reads (pseudocount) in > 20% of libraries ###
pseudo_val <- log2(0.01)
threshold <- 0.2
mask_over_threshold <- apply(miRNA_cov_mat_all, 1, function(x) mean(x == pseudo_val) > threshold)
miRNA_cov_mat_all_filt <- miRNA_cov_mat_all[!mask_over_threshold, ]

### 4. Keep microRNAs with low variance across libraries ###
miRNA_var_dt <- data.table(
  miRNA = rownames(miRNA_cov_mat_all_filt),
  variance = apply(miRNA_cov_mat_all_filt, 1, var)
)
cutoff <- 4
stable_miRNAs <- miRNA_var_dt[variance <= cutoff, miRNA]

### 5. Renormalize with the stable microRNAs and keep those within 2-fold between testes and ovaries ###
miRNA_cov_tab_all2 <- miRNA_cov_tab_all2[V1 %in% stable_miRNAs]
for (i in seq_along(metadata$Library)) {
  lib <- metadata$Library[i]
  replicat <- paste0(metadata$Species_Tissue[i], "_", metadata$Replicate[i])
  count_file <- grep(pattern = lib, x = count_files, value = T)
  meancov_file <- grep(pattern = lib, x = meancov_files, value = T)
  counts_tab <- fread(paste0(counts_dir, count_file)) %>% filter(V1 %in% stable_miRNAs)
  meancov_tab <- fread(paste0(counts_dir, meancov_file)) %>% filter(V1 %in% stable_miRNAs)
  mapped_reads <- sum(counts_tab$V4)
  norm_cov <- meancov_tab$V4 / mapped_reads * 1e6 + 0.01
  miRNA_cov_tab_all2[,(replicat) := log2(norm_cov)]
}

miRNA_cov_mvf_all <- miRNA_cov_avgs_all[V1 %in% stable_miRNAs]
for (j in seq_along(species)) {
  spec <- species[j]
  reps_colnames <- colnames(miRNA_cov_tab_all2)
  ova_colnames <- grep(pattern = paste0(spec, "_ova"), x = reps_colnames, value = T)
  tes_colnames <- grep(pattern = paste0(spec, "_tes"), x = reps_colnames, value = T)
  avg_ova <- miRNA_cov_tab_all2[,..ova_colnames] %>% rowMeans()
  avg_tes <- miRNA_cov_tab_all2[,..tes_colnames] %>% rowMeans()
  miRNA_cov_mvf_all[,(spec) := avg_tes - avg_ova]
}
miRNA_cov_mvf_all[,mvf_avg := rowMeans(miRNA_cov_mvf_all[,2:6])]
stable_miRNA_final <- miRNA_cov_mvf_all[mvf_avg > -1 & mvf_avg < 1][[1]]
print(paste(length(stable_miRNA_final), "stable microRNAs"))

fwrite(
  data.table(miRNA = stable_miRNA_final),
  file = paste0(tables_dir, "stable_miRNAs_below_cutoff_for_piRNA_norm.tsv"),
  sep = "\t",
  col.names = FALSE
)
