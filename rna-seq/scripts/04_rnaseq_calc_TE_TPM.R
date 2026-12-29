# Calculate TE and gene TPM for each library and species/tissue averages
# TE lengths from featureCounts (summed length of all genomic copies) are first replaced with the
# consensus length of each TE, so TE RPK/TPM is per consensus length
# TE RPK is normalized by the summed RPK of genes (x 1e6), so TE TPM is on the same scale as gene TPM
# A second set of tables also divides TE TPM by TE genomic coverage (WGS) before log2
# Run from rna-seq/scripts/:  Rscript 04_rnaseq_calc_TE_TPM.R
# Inputs:  ../processed/featcounts/*_repeat_featcounts_star.txt         (03_rnaseq_feature_counts.sh)
#          ../processed/featcounts/*_gene_featcounts_star.txt           (03_rnaseq_feature_counts.sh)
#          ../../reference/te_consensus/nasuta_group_consesus_repeat_list.txt (TE, class, family, consensus length)
#          ../../reference/tables/nasuta_group_TE_gcov_nolog.txt          (wgs/scripts/07_wgs_make_TE_cov_table.R)
# Outputs (log2(TPM + 0.0001)) in ../../reference/tables/:
#          nasuta_group_TE_TPM_reps_all_TE_len_adj_star_feacou_gene_sum.txt            per replicate
#          nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt             species_tissue averages
#          ..._gcov_norm.txt versions of both                                        TPM / TE genomic coverage
#          <species>_gene_TPM_reps_all_star_feacou_gene_sum.txt                         gene TPM per replicate
#          <species>_gene_TPM_avg_all_star_feacou_gene_sum.txt                          gene TPM species_tissue averages
#          (gene TPM tables are per species because each species has its own gene annotation)

library(dplyr)
library(data.table)

### Directories (Relative paths from rna-seq/scripts/) ###
metadata_dir <- "../../reference/metadata/"
featcounts_dir <- "../processed/featcounts/"
TE_list_dir <- "../../reference/te_consensus/"
tables_dir <- "../../reference/tables/"

### Define variables ###
win <- "all"

### File names ###
RNA_metadata_file <- "rnaseq_metadata.tsv"
repeat_files <- list.files(path = featcounts_dir, pattern = "_repeat_featcounts_star.txt") %>%
  grep(pattern = "summary", invert = T, value = T) %>%
  grep(pattern = "gene", invert = T, value = T)
gene_files <- list.files(path = featcounts_dir, pattern = "_gene_featcounts_star.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
gDNA_cov_file <- "nasuta_group_TE_gcov_nolog.txt"
TE_out_avg_TPM <- paste0("nasuta_group_TE_TPM_avg_", win, "_TE_len_adj_star_feacou_gene_sum.txt")
TE_out_reps_TPM <- paste0("nasuta_group_TE_TPM_reps_",win, "_TE_len_adj_star_feacou_gene_sum.txt")
TE_out_avg_TPM_gcov_norm <- sub(".txt", "_gcov_norm.txt",TE_out_avg_TPM)
TE_out_reps_TPM_gcov_norm <- sub(".txt", "_gcov_norm.txt",TE_out_reps_TPM)
# gene TPM files are per species (different gene sets); <spec> is filled in inside the loop
gene_out_avg_TPM <- paste0("_gene_TPM_avg_", win, "_star_feacou_gene_sum.txt")
gene_out_reps_TPM <- paste0("_gene_TPM_reps_", win, "_star_feacou_gene_sum.txt")

### Check for the TE list ###
if (!file.exists(paste0(TE_list_dir, TE_list_file))) {
  stop("Missing TE list. Make it first with: Rscript ../../reference/scripts/setup/04_make_TE_list.R")
}

### Open references and data ###
metadata_tab <- fread(file = paste0(metadata_dir, RNA_metadata_file))
# Columns used below: Sample, Species_Tissue (e.g. alb_ova), Replicate (e.g. alb_ova_rep1), Species (e.g. alb)
metadata_tab[, `:=`(Sample = Sample_ID,
                    Species_Tissue = paste0(spec, "_", tis),
                    Replicate = paste0(spec, "_", tis, "_", Replicate),
                    Species = spec)]
TE_list_tab <- fread(paste0(TE_list_dir, TE_list_file))
gDNA_cov_tab <- fread(paste0(tables_dir, gDNA_cov_file))
colnames(TE_list_tab) <- c("TE", "Class", "Family", "Length")

# TE names for the length swap
# Note: ":" is replaced with "_" in TE names here, but the SAF/featureCounts names keep ":".
# The 4 TEs with ":" in their names (e.g. Su.gi-4:14363745..14364193_LTR) are therefore not
# length adjusted and keep their featureCounts length (as in the analysis that was run).
TE_list <- fread(file = paste0(TE_list_dir, TE_list_file)) %>%
  mutate(V1 = sub("#.*","",V1)) %>%
  mutate(V1 = sub(":", "_", V1))
gDNA_cov_tab <- gDNA_cov_tab[match(TE_list_tab$TE, gDNA_cov_tab$TE)]
### Define species ###
species <- c("alb", "nas", "kep", "sul", "pal")

#empty tables to add TPM to
TE_TPM_tab_all <- data.table(TE = TE_list_tab$TE)
TE_TPM_tab_all_gcov_norm <- data.table(TE = TE_list_tab$TE)
TE_TPM_tab_avg <- data.table(TE = TE_list_tab$TE)
TE_TPM_tab_avg_gcov_norm <- data.table(TE = TE_list_tab$TE)

for (i in seq_along(species)) {
  ### Species and other names setup ###
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")
  spec_ova_reps <- metadata_tab[Species_Tissue == spec_ova][,Replicate]
  spec_tes_reps <- metadata_tab[Species_Tissue == spec_tes][,Replicate]
  spec_meta <- metadata_tab[Species == spec]
  lib_names <- spec_meta$Sample
  ###

  ### Counts table setup ###
  rep_file1 <- grep(lib_names[1], repeat_files, value = T)
  gene_file1 <- grep(lib_names[1], gene_files, value = T)
  rep_counts_tab <- fread(paste0(featcounts_dir, rep_file1))[,c("Geneid", "Length")]

  ### Replace featureCounts TE lengths with TE consensus lengths ###
  for (k in seq_along(rep_counts_tab$Geneid)) {
    if (rep_counts_tab$Geneid[k] %in% TE_list$V1) {
      TE_len_idx <- match(rep_counts_tab$Geneid[k],TE_list$V1)
      TE_length <- TE_list$V4[TE_len_idx]
      rep_counts_tab[k, Length := TE_length]
    }
  }
  gene_counts_tab <- fread(paste0(featcounts_dir, gene_file1))[,c("Geneid", "Length")]
  ###

  ### Get gDNA cov for species_tissues
  ova_gcov <- gDNA_cov_tab[[(spec_ova)]]
  tes_gcov <- gDNA_cov_tab[[(spec_tes)]]

  ### Construct counts tables ###
  for (j in seq_along(lib_names)) {
    ### File names and replicate name
    lib_name <- lib_names[j]
    rep_file <- grep(lib_name, repeat_files, value = T)
    gene_file <- grep(lib_name, gene_files, value = T)

    replicate_name <- spec_meta[j, Replicate]
    ###
    ### Open counts and add to counts table (column 7 = counts)
    rep_counts <- fread(paste0(featcounts_dir, rep_file))[[7]]
    gene_counts <- fread(paste0(featcounts_dir, gene_file))[[7]]

    rep_counts_tab[, (replicate_name) := rep_counts]
    gene_counts_tab[, (replicate_name) := gene_counts]
    ###
  }
  ###### Get repeat + gene RPK sums ######
  all_counts_tab <- rbind(gene_counts_tab, rep_counts_tab)
  all_cols <- names(all_counts_tab)[-1:-2]
  all_TPM_tab <- all_counts_tab[, (all_cols) := lapply(.SD, function(x) (x / Length) * 1000), .SDcols = all_cols]
  all_sums <- all_TPM_tab[, lapply(.SD, sum), .SDcols = all_cols]
  ###

  ###### Calculate gene TPM ######
  ### select the columns you want to operate on
  gene_cols <- names(gene_counts_tab)[-1:-2]
  ###

  ### normalize by gene length and scale by 1000
  gene_TPM_tab <- gene_counts_tab[, (gene_cols) := lapply(.SD, function(x) (x / Length) * 1000), .SDcols = gene_cols]
  gene_sums <- gene_TPM_tab[, lapply(.SD, sum), .SDcols = gene_cols]
  ###

  ### normalize to column sum x 1e6, get gene medians
  gene_TPM_tab[, (gene_cols) := lapply(.SD, function(x) ((x / sum(x)) * 1e6)), .SDcols = gene_cols]

  gene_medians <- gene_TPM_tab[, lapply(.SD, median), .SDcols = gene_cols]

  ### add pseudo counts and log2 final values
  gene_TPM_tab[, (gene_cols) := lapply(.SD, function(x) log2(x + 0.0001)), .SDcols = gene_cols]
  ###

  ### Gene TPM tables for this species (same format as the TE TPM tables)
  ### per replicate values
  gene_TPM_tab_all <- gene_TPM_tab[, c("Geneid", gene_cols), with = FALSE]
  setnames(gene_TPM_tab_all, "Geneid", "Gene")
  ### Calculate the averages for gene TPM (all replicates of each species_tissue)
  gene_TPM_tab_avg <- data.table(Gene = gene_TPM_tab_all$Gene)
  ova_gene_TPM_avg <- rowMeans(gene_TPM_tab_all[,..spec_ova_reps])
  tes_gene_TPM_avg <- rowMeans(gene_TPM_tab_all[,..spec_tes_reps])
  gene_TPM_tab_avg[,(spec_ova) := ova_gene_TPM_avg][,(spec_tes) := tes_gene_TPM_avg]

  fwrite(gene_TPM_tab_all, paste0(tables_dir, spec, gene_out_reps_TPM), sep = "\t", col.names = T, row.names = F, quote = F)
  fwrite(gene_TPM_tab_avg, paste0(tables_dir, spec, gene_out_avg_TPM), sep = "\t", col.names = T, row.names = F, quote = F)
  ###

  ###### Calculate TE TPM ######
  ### Filtering repeat counts for TEs ###
  colnames(rep_counts_tab) <- c("TE", "Length", all_cols)
  TE_counts_tab <- rep_counts_tab[TE %in% TE_list_tab$TE]
  ### Adding missing TEs back into counts table ###
  all_TEs <- TE_list_tab[, .(TE)]

  TE_TPM_tab <- merge(all_TEs, TE_counts_tab, by = "TE", all.x = TRUE, sort = FALSE)
  ### Get column names to do the TPM calculations
  TE_cols <- names(TE_TPM_tab)[-1:-2]
  stopifnot(identical(TE_cols, names(gene_medians)))
  ### Normalize counts by length of TE x 1000 to get TE RPK
  TE_TPM_tab <- TE_TPM_tab[, (TE_cols) := lapply(.SD, function(x) (x / Length) * 1000), .SDcols = TE_cols]
  TE_sums <- TE_TPM_tab[, lapply(.SD, sum, na.rm = TRUE), .SDcols = TE_cols]

  ### Normalize RPK by sum of Gene TPM
  TE_TPM_tab[, (TE_cols) := Map(function(x, m) x / m * 1e6, .SD, gene_sums), .SDcols = TE_cols]

  ### Normalize TE TPM by genomic coverage of TE ###
  TE_TPM_gcov_norm_tab <- copy(TE_TPM_tab)

  TE_TPM_gcov_norm_tab[, (spec_ova_reps) := lapply(.SD, function(x) x / ova_gcov), .SDcols = spec_ova_reps]
  TE_TPM_gcov_norm_tab[, (spec_tes_reps) := lapply(.SD, function(x) x / tes_gcov), .SDcols = spec_tes_reps]
  ### add pseudo count and log2 final values
  TE_TPM_tab[, (TE_cols) := lapply(.SD, function(x) log2(x + 0.0001)), .SDcols = TE_cols]
  TE_TPM_gcov_norm_tab[, (TE_cols) := lapply(.SD, function(x) log2(x + 0.0001)), .SDcols = TE_cols]
  ### append replicate values to master tables
  TE_TPM_tab_all <- cbind(TE_TPM_tab_all, TE_TPM_tab[,..TE_cols])
  TE_TPM_tab_all_gcov_norm <-  cbind(TE_TPM_tab_all_gcov_norm, TE_TPM_gcov_norm_tab[,..TE_cols])
  ### Calculate the averages for TE TPM and append to master table for averages
  ova_TPM_avg <- rowMeans(TE_TPM_tab[,..spec_ova_reps])
  tes_TPM_avg <- rowMeans(TE_TPM_tab[,..spec_tes_reps])
  TE_TPM_tab_avg[,(spec_ova) := ova_TPM_avg][,(spec_tes) := tes_TPM_avg]
  ### Calculate the averages for TE TPM normalized by genomic coverage and append to master table for averages
  ova_TPM_avg_gcov_norm <- rowMeans(TE_TPM_gcov_norm_tab[,..spec_ova_reps])
  tes_TPM_avg_gcov_norm <- rowMeans(TE_TPM_gcov_norm_tab[,..spec_tes_reps])
  TE_TPM_tab_avg_gcov_norm[,(spec_ova) := ova_TPM_avg_gcov_norm][,(spec_tes) := tes_TPM_avg_gcov_norm]
}

fwrite(TE_TPM_tab_all, paste0(tables_dir, TE_out_reps_TPM), sep = "\t", col.names = T, row.names = F, quote = F)
fwrite(TE_TPM_tab_avg, paste0(tables_dir, TE_out_avg_TPM), sep = "\t", col.names = T, row.names = F, quote = F)

fwrite(TE_TPM_tab_all_gcov_norm, paste0(tables_dir, TE_out_reps_TPM_gcov_norm), sep = "\t", col.names = T, row.names = F, quote = F)
fwrite(TE_TPM_tab_avg_gcov_norm, paste0(tables_dir, TE_out_avg_TPM_gcov_norm), sep = "\t", col.names = T, row.names = F, quote = F)
