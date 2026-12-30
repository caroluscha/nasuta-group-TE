# Figure 4A: heatmap of TE ping-pong z-scores (replicate averages, filtered)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/pingpong_zscore_heat.R
# Input:  reference/tables/TE_piRNA_pingpong_zscores_avg_v3_FILTERED.txt   (small-rna-seq/scripts/16_srnaseq_pingpong_zscore_filter_avg_qc.R)
# Output: plots/Figure4A_pingpong_zscore_heatmap.pdf
# Rows = species/tissue (fixed order), columns = TEs (hierarchically clustered).
# TEs with no z-score in any sample are left out; other missing z-scores (no piRNAs, incalculable,
# or replicates disagree) are set to -2 and shown in black ("undetected").
library(data.table)
library(ComplexHeatmap)
library(circlize)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File Names ###
TE_zscore_avg_file <- "TE_piRNA_pingpong_zscores_avg_v3_FILTERED.txt"
out_heat <- "Figure4A_pingpong_zscore_heatmap.pdf"

### Open files ###
TE_zscore_tab <- fread(file.path(tables_dir, TE_zscore_avg_file))

zscore_mat <- as.matrix(TE_zscore_tab[,-1], rownames = TE_zscore_tab$feature)
# drop TEs with no z-score in any sample; set remaining missing values to -2 ("undetected")
zscore_mat_nona_row <- zscore_mat[rowSums(is.na(zscore_mat)) < ncol(zscore_mat), ]
zscore_mat_nona_row[is.na(zscore_mat_nona_row)] <- -2
zscore_mat_flipped <- t(zscore_mat_nona_row)
rownames(zscore_mat_flipped) <- gsub("_", " ", rownames(zscore_mat_flipped))

### Heatmap ###
col_fun <- colorRamp2(
  c(-2, 0, 15),
  c("black", "white", "red")
)

hmap_flipped <- Heatmap(
  zscore_mat_flipped,
  col = col_fun,
  na_col = "black",
  cluster_rows = FALSE,              # rows are samples
  cluster_columns = TRUE,            # columns are TEs
  row_names_side = "left",           # sample names
  row_names_rot = 0,
  show_column_names = FALSE,         # TE names not shown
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

pdf(paste0(out_dir, out_heat), width = 12, height = 3)
draw(hmap_flipped)
dev.off()
