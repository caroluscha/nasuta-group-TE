# Compare miRNAs between ovaries and testes and pick stable miRNAs for normalization
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/miRNA_compare_and_norm.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)
library(ComplexHeatmap)
library(igraph)
library(dplyr)
library(ggplot2)

### Directories ###
counts_dir <- "../processed/outbed/wholeseq/"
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
miRNA_cov_mvf_all <- copy(miRNA_cov_tab_all)
miRNA_cov_tab_all2 <- copy(miRNA_cov_tab_all)
species <- c("alb", "nas", "kep", "sul", "pal")
i <- 1
for (i in seq_along(metadata$Library)) {
  lib <- metadata$Library[i]
  spec_tis <- metadata$Species_Tissue[i]
  rep_i <- metadata$Replicate[i]
  replicat <- paste0(spec_tis, "_", rep_i)

  count_file <- grep(pattern = lib, x = count_files, value = T)
  meancov_file <- grep(pattern = lib, x = meancov_files, value = T)

  counts_tab <- fread(paste0(counts_dir, count_file)) %>% filter(!V1 %in% tes_bias_miRNA)
  meancov_tab <- fread(paste0(counts_dir, meancov_file)) %>% filter(!V1 %in% tes_bias_miRNA)

  mapped_reads <- sum(counts_tab[]$V4)

  norm_cov <- meancov_tab$V4 / mapped_reads * 1e6 + 0.01

  miRNA_cov_tab_all[,(replicat) := log2(norm_cov)]

}
j <- 1

miRNA_cov_mat_all <- as.matrix(miRNA_cov_tab_all[,-1],rownames = miRNA_cov_tab_all[[1]])
# log2 pseudocount value
pseudo_val <- log2(0.01)

# number of samples
n_samples <- ncol(miRNA_cov_mat_all)

# threshold (e.g., 20%)
threshold <- 0.2

# TRUE if >20% of samples in row equal pseudo_val
mask_over_threshold <- apply(
  miRNA_cov_mat_all,
  1,
  function(x) mean(x == pseudo_val) > threshold
)

miRNA_cov_mat_all_filt <- miRNA_cov_mat_all[!mask_over_threshold, ]

miRNA_var_dt <- data.table(
  miRNA = rownames(miRNA_cov_mat_all_filt),
  variance = apply(miRNA_cov_mat_all_filt, 1, var),
  mean = apply(miRNA_cov_mat_all_filt, 1, mean)
)

miRNA_var_dt[, sd := sqrt(variance)]
miRNA_var_dt[, cv := sd / mean]

# Sort by variance
setorder(miRNA_var_dt, variance)

ggplot(miRNA_var_dt, aes(x = reorder(miRNA, variance), y = variance)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    title = "Variance of stable miRNAs",
    x = "miRNA",
    y = "Variance across samples"
  ) +
  theme_minimal(base_size = 12)

cutoff <- 4

# Select miRNAs below or equal to cutoff
stable_miRNAs <- miRNA_var_dt[variance <= cutoff, miRNA]

miRNA_cov_mat_all_filt2 <- miRNA_cov_mat_all_filt[rownames(miRNA_cov_mat_all_filt) %in% stable_miRNAs,]

miRNA_cov_mat_all.cor <- cor(miRNA_cov_mat_all_filt2, method = "spearman")

heat.cor <- Heatmap(miRNA_cov_mat_all.cor)
heat.cor

miRNA_cor <- cor(t(miRNA_cov_mat_all_filt2), method = "spearman")

miRNA_heat.cor <- Heatmap(miRNA_cor,
                          show_row_names = F,
                          show_column_names = F)

miRNA_heat.cor

#renormalize

miRNA_cov_tab_all2 <- miRNA_cov_tab_all2[V1 %in% stable_miRNAs]
for (i in seq_along(metadata$Library)) {
  lib <- metadata$Library[i]
  spec_tis <- metadata$Species_Tissue[i]
  rep_i <- metadata$Replicate[i]
  replicat <- paste0(spec_tis, "_", rep_i)

  count_file <- grep(pattern = lib, x = count_files, value = T)
  meancov_file <- grep(pattern = lib, x = meancov_files, value = T)

  counts_tab <- fread(paste0(counts_dir, count_file)) %>% filter(V1 %in% stable_miRNAs)
  meancov_tab <- fread(paste0(counts_dir, meancov_file)) %>% filter(V1 %in% stable_miRNAs)

  mapped_reads <- sum(counts_tab[]$V4)

  norm_cov <- meancov_tab$V4 / mapped_reads * 1e6 + 0.01

  miRNA_cov_tab_all2[,(replicat) := log2(norm_cov)]

}

miRNA_cov_mat_all_filt3 <- as.matrix(miRNA_cov_tab_all2[,-1],rownames = miRNA_cov_tab_all2[[1]])

miRNA_cov_mat_all.cor1 <- cor(miRNA_cov_mat_all_filt3, method = "spearman")

heat.cor1 <- Heatmap(miRNA_cov_mat_all.cor)
heat.cor1

miRNA_cor1 <- cor(t(miRNA_cov_mat_all_filt3), method = "spearman")

miRNA_heat.cor1 <- Heatmap(miRNA_cor,
                          show_row_names = F,
                          show_column_names = F)

miRNA_heat.cor1

miRNA_cov_avgs_all <- miRNA_cov_avgs_all[V1 %in% stable_miRNAs]
miRNA_cov_mvf_all <- miRNA_cov_avgs_all[V1 %in% stable_miRNAs]
for (j in seq_along(species)) {
  spec <- species[j]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  reps_colnames <- colnames(miRNA_cov_tab_all)
  ova_colnames <- grep(pattern = spec_ova, x = reps_colnames, value = T)
  tes_colnames <- grep(pattern = spec_tes, x = reps_colnames, value = T)

  avg_ova <- miRNA_cov_tab_all2[,..ova_colnames] %>% rowMeans()
  avg_tes <- miRNA_cov_tab_all2[,..tes_colnames] %>% rowMeans()

  mvf_express <- avg_tes - avg_ova

  miRNA_cov_avgs_all[,(spec_ova) := avg_ova][,(spec_tes) := avg_tes]
  miRNA_cov_mvf_all[,(spec) := mvf_express]

}

miRNA_cov_mvf_all[,mvf_avg := rowMeans(miRNA_cov_mvf_all[,2:6])]

stable_miRNA_final <- miRNA_cov_mvf_all[mvf_avg > -1 & mvf_avg < 1][[1]]

fwrite(
  data.table(miRNA = stable_miRNA_final),
  file = paste0(tables_dir, "stable_miRNAs_below_cutoff_for_piRNA_norm.tsv"),
  sep = "\t",
  col.names = FALSE
)

# # --------------------------------------------------------
# # Step 1: Melt correlation matrix into long table
# # --------------------------------------------------------
#
# # convert correlation matrix to long data.table
# cor_long <- as.data.table(as.table(miRNA_cor))
# setnames(cor_long, c("miRNA1", "miRNA2", "rho"))
#
# # remove self-correlations
# cor_long <- cor_long[miRNA1 != miRNA2]
#
# # remove duplicates (since matrix is symmetric)
# cor_long[, pair := ifelse(miRNA1 < miRNA2,
#                           paste(miRNA1, miRNA2, sep = "_"),
#                           paste(miRNA2, miRNA1, sep = "_"))]
# cor_long <- unique(cor_long, by = "pair")
# cor_long[, pair := NULL]  # drop helper column
#
# # --------------------------------------------------------
# # Step 2: Build graph of highly correlated miRNAs
# # --------------------------------------------------------
#
# threshold <- 0.8
#
# # keep only strong correlations
# edges_strong <- cor_long[abs(rho) >= threshold]
#
# cat("Number of strong edges (|rho| ≥", threshold, "):", nrow(edges_strong), "\n")
#
# # create igraph
# g <- graph_from_data_frame(edges_strong, directed = FALSE)
#
# cat("Graph has", gorder(g), "nodes and", gsize(g), "edges at threshold", threshold, "\n")
#
# # --------------------------------------------------------
# # Step 3: Find communities
# # --------------------------------------------------------
#
# comm <- cluster_louvain(g)
#
# cat("Found", length(sizes(comm)), "communities\n")
# print(sizes(comm))
#
# # find the largest community
# comm_sizes <- sizes(comm)
#
# # order them descending
# ordered_comms <- order(comm_sizes, decreasing = TRUE)
#
# # first largest:
# largest_comm <- ordered_comms[1]
#
# # second largest:
# second_largest_comm <- ordered_comms[2]
# third_largest_comm <- ordered_comms[3]
#
# # extract members of second largest
# second_members <- names(membership(comm))[membership(comm) == second_largest_comm]
#
# members <- names(membership(comm))[membership(comm) == largest_comm]
#
# third_members <- names(membership(comm))[membership(comm) == third_largest_comm]
#
# cat("Largest correlated group (community", largest_comm, ") has", length(members), "miRNAs:\n")
# print(members)
# print(second_members)
# print(third_members)
# # save to file
# fwrite(data.table(miRNA = members), file = "most_correlated_miRNAs.txt", sep = "\t", col.names = FALSE)
#
# # --------------------------------------------------------
# # Optional: plot largest community
# # --------------------------------------------------------
#
# sub_g <- induced_subgraph(g, vids = members)
#
# plot(
#   sub_g,
#   vertex.label.cex = 0.7,
#   vertex.size = 5,
#   vertex.color = "lightblue",
#   edge.color = "grey",
#   main = "Most correlated miRNA group"
# )
#
#
# stable_miRNAs <- c(
#   "dvi-miR-8-5p_MIMAT0032077_Drosophila_virilis_miR-8-5p",
#   "dvi-let-7_MIMAT0008980_Drosophila_virilis_let-7",
#   "dvi-miR-1-3p_MIMAT0008959_Drosophila_virilis_miR-1-3p",
#   "dvi-miR-7-5p_MIMAT0008931_Drosophila_virilis_miR-7-5p",
#   "dvi-miR-10-5p_MIMAT0008960_Drosophila_virilis_miR-10-5p",
#   "dvi-miR-10-3p_MIMAT0032083_Drosophila_virilis_miR-10-3p",
#   "dvi-miR-125-5p_MIMAT0008917_Drosophila_virilis_miR-125-5p",
#   "dvi-miR-2a-2-5p_MIMAT0032042_Drosophila_virilis_miR-2a-2-5p",
#   "dvi-miR-2b-5p_MIMAT0032075_Drosophila_virilis_miR-2b-5p",
#   "dvi-miR-2c-3p_MIMAT0008910_Drosophila_virilis_miR-2c-3p",
#   "dvi-miR-9a-3p_MIMAT0032057_Drosophila_virilis_miR-9a-3p",
#   "dvi-miR-9a-5p_MIMAT0008929_Drosophila_virilis_miR-9a-5p",
#   "dvi-miR-9b-5p_MIMAT0008925_Drosophila_virilis_miR-9b-5p",
#   "dvi-miR-9b-3p_MIMAT0032055_Drosophila_virilis_miR-9b-3p",
#   "dvi-miR-92a-5p_MIMAT0032099_Drosophila_virilis_miR-92a-5p",
#   "dvi-miR-92a-3p_MIMAT0008979_Drosophila_virilis_miR-92a-3p",
#   "dvi-miR-92b-3p_MIMAT0008962_Drosophila_virilis_miR-92b-3p",
#   "dvi-miR-79-3p_MIMAT0008975_Drosophila_virilis_miR-79-3p",
#   "dvi-miR-12-5p_MIMAT0008911_Drosophila_virilis_miR-12-5p",
#   "dvi-miR-12-3p_MIMAT0032045_Drosophila_virilis_miR-12-3p",
#   "dvi-miR-13a-3p_MIMAT0008912_Drosophila_virilis_miR-13a-3p",
#   "dvi-miR-13b-3p_MIMAT0008938_Drosophila_virilis_miR-13b-3p",
#   "dvi-miR-14-3p_MIMAT0008971_Drosophila_virilis_miR-14-3p",
#   "dvi-miR-100-5p_MIMAT0008973_Drosophila_virilis_miR-100-5p",
#   "dvi-miR-190-5p_MIMAT0035560_Drosophila_virilis_miR-190-5p"
# )
#
# mat_stable <- miRNA_cov_mat_all_filt[
#   rownames(miRNA_cov_mat_all_filt) %in% stable_miRNAs,
# ]
#
#
# # Compute metrics
# miRNA_var_dt <- data.table(
#   miRNA = rownames(mat_stable),
#   variance = apply(mat_stable, 1, var),
#   mean = apply(mat_stable, 1, mean)
# )
#
# miRNA_var_dt[, sd := sqrt(variance)]
# miRNA_var_dt[, cv := sd / mean]
#
# # Sort by variance
# setorder(miRNA_var_dt, variance)
#
# # Save results
# #fwrite(miRNA_var_dt, "stable_miRNAs_variance.tsv", sep = "\t")
#
# # Print
# print(miRNA_var_dt)
#
# # Plot variance
# ggplot(miRNA_var_dt, aes(x = reorder(miRNA, variance), y = variance)) +
#   geom_col(fill = "steelblue") +
#   coord_flip() +
#   labs(
#     title = "Variance of stable miRNAs",
#     x = "miRNA",
#     y = "Variance across samples"
#   ) +
#   theme_minimal(base_size = 12)
#
#
# cutoff <- 4
#
# # Select miRNAs below or equal to cutoff
# stable_miRNAs <- miRNA_var_dt[variance <= cutoff, miRNA]
#
# # Print the selected miRNAs
# cat(stable_miRNAs, sep = "\n")

