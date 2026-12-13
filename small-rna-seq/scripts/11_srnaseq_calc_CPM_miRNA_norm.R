# CPM of reads per repeat/gene, normalized by stable miRNA counts
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/get_sRNA_featurecounts_CPM.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(forcats)

rm(list = ls())

### Directories ###
rep_gene <- "repeat"
feature_counts_dir <- "../processed/subcounts/mapped/"
metadata_dir <- "../../reference/metadata/"
miRNA_counts_dir <- "../processed/outbed/wholeseq/"
tables_dir <- "../../reference/tables/"
out_dir <- paste0("../processed/CPM/", rep_gene, "/")

### Define Variables ###
#end_pat <- paste0("_23_30bp_plus_strand_", rep_gene, "_subcounts.txt")
#out_end_pat_avg <- paste0("_ncRNAfiltered_23_30bp_CPM_plus_strand_", rep_gene, "_avgs.txt")
end_pat <- paste0("_23_30bp_", rep_gene, "_subcounts.txt")
out_end_pat_avg <- paste0("_ncRNAfiltered_23_30bp_CPM_", rep_gene, "_avgs_miRNA_norm.txt")
#end_pat <- paste0("_23_30bp_plus_strand_", rep_gene, "_subcounts.txt")
#out_end_pat_avg <- paste0("_ncRNAfiltered_23_30bp_CPM_plus_strand_", rep_gene, "_avgs_miRNA_norm.txt")

out_end_pat_reps <- sub("avgs", "reps_nolog", out_end_pat_avg)

### Files ###
feature_counts_files <- list.files(path = feature_counts_dir, pattern = end_pat) %>%
  grep(pattern = "summary", value = T, invert = T) %>%
  grep(pattern = "ncRNAfiltered", value = T)
feature_counts_summary_files <- list.files(path = feature_counts_dir, pattern = paste0(end_pat,".summary"))
metadata_file <- "srnaseq_metadata.tsv"
miRNA_counts_files <- list.files(path = miRNA_counts_dir, pattern = "wholeseq_sorted_counts.bed")
miRNA_norm_list_file <- "stable_miRNAs_below_cutoff_for_piRNA_norm.tsv"

### Open files ###
meta_data <- fread(paste0(metadata_dir, metadata_file))
mapped_reads_cat <- c("Assigned", "Unassigned_NoFeatures", "Unassigned_Ambiguity", "Unassigned_MultiMapping")
miRNA_list <- fread(paste0(tables_dir, miRNA_norm_list_file), header = F)[[1]]

### Define Variables ###
species <- unique(meta_data$Species)

spec <-  "nas"
for (spec in species) {
  meta_spec <- meta_data[Species == spec]
  species_tissue <- unique(meta_spec$Species_Tissue)
  setup_file <- grep(x = feature_counts_files, pattern = meta_spec[[1,1]], value = T)
  CPM_reps <- fread(paste0(feature_counts_dir, setup_file))[,1]
  CPM_avgs <- fread(paste0(feature_counts_dir, setup_file))[,1]
  i <- 1
  for (i in seq_along(species_tissue)) {
    spec_tis <- species_tissue[i]
    meta_spec_tis <- meta_spec[Species_Tissue == spec_tis]
    avgs_tab <- data.table()
    j <- 2
    for (j in seq_along(meta_spec_tis$Library)) {
      libr <- meta_spec_tis$Library[j]
      feature_counts_file <- grep(x = feature_counts_files, pattern = libr, value = T)
      feature_counts_summary_file <- grep(x = feature_counts_summary_files, pattern = libr, value = T)
      miRNA_counts_file <- grep(x = miRNA_counts_files, pattern = libr, value = T)

      counts <- fread(paste0(feature_counts_dir, feature_counts_file))
      summary_counts <- fread(paste0(feature_counts_dir, feature_counts_summary_file)) %>%
        filter(Status %in% mapped_reads_cat)
      miRNA_counts <- fread(paste0(miRNA_counts_dir, miRNA_counts_file))[V1 %in% miRNA_list]

      #tot_mapped <- sum(summary_counts[[2]])
      tot_mapped <- sum(miRNA_counts[[4]])

      CPM <- (counts[[7]] / tot_mapped + 1e-8) * 1e6
      spec_tis_rep <- paste0(spec_tis,"_", meta_spec_tis$Replicate[j])
      CPM_reps[,(spec_tis_rep) := CPM]
      avgs_tab[,(spec_tis_rep) := log2(CPM)]
    }
    CPM_avg <- rowMeans(avgs_tab)
    CPM_avgs[,(spec_tis) := CPM_avg]
    print(paste0(spec_tis, " avg added"))
  }
  out_avg <- paste0(spec, out_end_pat_avg)
  out_reps <- paste0(spec, out_end_pat_reps)

  fwrite(x = CPM_avgs, file = paste0(out_dir, out_avg), row.names = F, col.names = T, sep = "\t", quote = F )

  fwrite(x = CPM_reps, file = paste0(out_dir, out_reps), row.names = F, col.names = T, sep = "\t", quote = F )

}

