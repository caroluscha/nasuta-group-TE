# Figure 4A: heatmap of TE ping-pong z-scores
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/pingpong_zscore_heat.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

### Directories ###
tables_dir <- "../../reference/tables/"
sRNA_metadata_dir <- "../../reference/metadata/"
out_dir <- "../../plots/"

### File Names ###
TE_weighted_zscore_avg_file <- "TE_piRNA_pingpong_zscores_weighted_avg_v3_FILTERED.txt"
TE_zscore_avg_file <- "TE_piRNA_pingpong_zscores_avg_v3_FILTERED.txt"
sRNA_metadata_file <- "srnaseq_metadata.tsv"
out_heat <- "pingpong_zscore_heat_test.pdf"

### Open files ###
TE_zscore_tab <- fread(file.path(tables_dir, TE_zscore_avg_file))
sRNA_metadata <- fread(file.path(sRNA_metadata_dir, sRNA_metadata_file))

zscore_mat <- as.matrix(TE_zscore_tab[,-1], rownames = TE_zscore_tab$feature)
zscore_mat_nona_row <- zscore_mat[rowSums(is.na(zscore_mat)) < ncol(zscore_mat), ]
zscore_mat_nona_row[is.na(zscore_mat_nona_row)] <- -2
zscore_mat_nona <- zscore_mat
zscore_mat_nona[is.na(zscore_mat_nona)] <- -2
zscore_mat_flipped <- t(zscore_mat_nona_row)

rownames(zscore_mat_flipped) <- gsub("_", " ", rownames(zscore_mat_flipped))

overlap_matrix <- outer(
  1:nrow(zscore_mat_nona_row), 1:nrow(zscore_mat_nona_row),
  Vectorize(function(i, j) sum(!is.na(zscore_mat_nona_row[i, ] & zscore_mat_nona_row[j, ])))
)
min(overlap_matrix)
col_fun <- colorRamp2(
  c(-2, 0, 15),
  c("black", "white", "red")
)

hmap <- Heatmap(
  zscore_mat_nona_row,
  col = col_fun,
  na_col = "black",
  cluster_columns = F,
  cluster_rows = T,
  column_names_side = "top",
  column_names_rot = 45,
  #column_labels = col_labels,
  #column_names_gp = gpar(fontsize = 18),
  #right_annotation = right_anno,
  show_row_names = F,
  heatmap_legend_param = list(
    at = c(-2, 0, 10, 20),
    labels = c("-2", "0", "10","20"),
    color_bar = "continuous",
    direction = "vertical",
    legend_width = unit(6, "cm"),
    title = "pingpong\nz-score",
    title_gp = gpar(fontsize = 16, fontface = "bold")
  )
)
hmap
hmap_flipped <- Heatmap(
  zscore_mat_flipped,
  col = col_fun,
  na_col = "black",
  cluster_rows = FALSE,              # rows are now samples
  cluster_columns = TRUE,           # columns are now TEs
  row_names_side = "left",          # sample names
  row_names_rot = 0,
  show_column_names = FALSE,        # TE names usually not shown
  heatmap_legend_param = list(
    at = c(-2, 0, 10, 20),
    labels = c("undetected", "0", "10", "20"),
    color_bar = "continuous",
    direction = "vertical",
    legend_width = unit(6, "cm"),
    title = "pingpong\nz-score",
    title_gp = gpar(fontsize = 9, fontface = "bold")
  )
)
hmap_flipped

pdf(paste0(out_dir, out_heat), width = 12, height = 3)
draw(hmap_flipped)
dev.off()
