# TE piRNA CPM tables (averages, replicates, and normalized by TE genomic coverage)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/get_TE_piRNA_CPM_table.R
library(dplyr)
library(data.table)

### Directories ###
CPM_dir <- "../processed/CPM/"
TE_list_dir <- "../../reference/te_consensus/"
tables_dir <- "../../reference/tables/"
out_dir <- "../../reference/tables/"

### Strands ###
# "" = both strands; "_plus_strand" = sense; "_minus_strand" = antisense
for (strand in c("", "_plus_strand", "_minus_strand")) {

  ### Files ###
  CPM_avgs_files <- list.files(path = CPM_dir, pattern = paste0("_23_30bp_CPM", strand, "_repeat_avgs_miRNA_norm.txt"))
  CPM_reps_files <- list.files(path = CPM_dir, pattern = paste0("_23_30bp_CPM", strand, "_repeat_reps_nolog_miRNA_norm.txt"))
  TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
  gcov_file <- "nasuta_group_TE_gcov_nolog.txt"
  out_file <- paste0("TE_piRNA_CPM", strand, "_avgs_miRNA_norm.txt")
  out_file_gcov <- paste0("TE_piRNA_CPM", strand, "_gcov_norm_avgs_miRNA_norm.txt")

  out_file_reps <- paste0("TE_piRNA_CPM", strand, "_repss_miRNA_norm.txt")
  out_file_gcov_reps <- paste0("TE_piRNA_CPM", strand, "_gcov_norm_repss_miRNA_norm.txt")
  ### Open files ###
  TE_list_tab <- fread(paste0(TE_list_dir, TE_list_file))
  gcov_table <- fread(paste0(tables_dir,gcov_file))[,TE := sub(":", "_", TE)][order(match(TE, TE_list_tab$V1))]

  ### Define Variables ###
  species <- c("alb", "nas", "kep", "sul", "pal")
  TE_list_dt <- data.table(TE = TE_list_tab$V1)
  TE_CPM_avg_tab_all <- data.table(TE = TE_list_tab$V1)
  TE_CPM_avg_gcov_norm_tab_all <- data.table(TE = TE_list_tab$V1)
  TE_CPM_reps_tab_all <- data.table(TE = TE_list_tab$V1)
  TE_CPM_reps_gcov_norm_tab_all <- data.table(TE = TE_list_tab$V1)
  for (i in seq_along(species)) {
    spec <- species[i]
    spec_ova <- paste0(spec, "_ova")
    spec_tes <- paste0(spec, "_tes")
    CPM_avg_file <- grep(pattern = spec, x = CPM_avgs_files, value = T)
    CPM_reps_file <- grep(pattern = spec, x = CPM_reps_files, value = T)
    CPM_avg_tab <- fread(paste0(CPM_dir, CPM_avg_file))
    CPM_reps_tab <- fread(paste0(CPM_dir, CPM_reps_file))
    setnames(CPM_avg_tab, "Geneid", "TE")
    setnames(CPM_reps_tab, "Geneid", "TE")

    ova_reps <- grep(pattern = spec_ova, x = colnames(CPM_reps_tab), value = T)
    tes_reps <- grep(pattern = spec_tes, x = colnames(CPM_reps_tab), value = T)

    TE_CPM_avg_tab <- merge(TE_list_dt, CPM_avg_tab, by = "TE", all.x = T, sort = F)
    TE_CPM_reps_tab <- merge(TE_list_dt, CPM_reps_tab, by = "TE", all.x = T, sort = F)

    TE_ova_CPM_gcov_norm_reps <- ((TE_CPM_reps_tab[,..ova_reps] - 0.01) / gcov_table[[(spec_ova)]] + 0.01) %>%
      as.matrix() %>% log2()
    TE_tes_CPM_gcov_norm_reps <- ((TE_CPM_reps_tab[,..tes_reps] - 0.01 ) / gcov_table[[(spec_tes)]] + 0.01) %>%
      as.matrix() %>% log2()

    TE_ova_CPM_gcov_norm <- TE_ova_CPM_gcov_norm_reps %>% rowMeans()
    TE_tes_CPM_gcov_norm <- TE_tes_CPM_gcov_norm_reps %>% rowMeans()

    TE_CPM_avg_tab_all <- cbind(TE_CPM_avg_tab_all, TE_CPM_avg_tab[,-1])
    TE_CPM_avg_gcov_norm_tab_all[,(spec_ova) := TE_ova_CPM_gcov_norm][,(spec_tes) := TE_tes_CPM_gcov_norm]

    TE_CPM_reps_tab_all <- cbind(TE_CPM_reps_tab_all, log2(TE_CPM_reps_tab[,-1]))
    TE_CPM_reps_gcov_norm_tab_all <- cbind(TE_CPM_reps_gcov_norm_tab_all, TE_ova_CPM_gcov_norm_reps, TE_tes_CPM_gcov_norm_reps)
  }

  fwrite(x = TE_CPM_avg_tab_all, file = paste0(out_dir, out_file), col.names = T, row.names = F, sep = "\t", quote = F)
  fwrite(x = TE_CPM_avg_gcov_norm_tab_all, file = paste0(out_dir, out_file_gcov), col.names = T, row.names = F, sep = "\t", quote = F)

  fwrite(x = TE_CPM_reps_tab_all, file = paste0(out_dir, out_file_reps), col.names = T, row.names = F, sep = "\t", quote = F)
  fwrite(x = TE_CPM_reps_gcov_norm_tab_all, file = paste0(out_dir, out_file_gcov_reps), col.names = T, row.names = F, sep = "\t", quote = F)
}
