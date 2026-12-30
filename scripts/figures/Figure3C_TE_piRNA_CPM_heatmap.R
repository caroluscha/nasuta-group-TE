# Figure 3C: heatmap of piRNA abundance on TEs (log2 CPM, normalized to stable microRNAs)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/piRNA_CPM_heatmap.R
# Input:  reference/tables/TE_piRNA_CPM_avgs_miRNA_norm.txt   (small-rna-seq/scripts/10_srnaseq_make_TE_piRNA_CPM_table.R)
# Output: plots/Figure3C_TE_piRNA_CPM_heatmap.pdf
# Rows = species/tissue (fixed order), columns = TEs (hierarchically clustered).
# Black = no piRNA reads (TEs missing from a sample are set to the same floor, log2(0.01)).
library(data.table)
library(ComplexHeatmap)
library(circlize)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File Names ###
piRNA_CPM_file <- "TE_piRNA_CPM_avgs_miRNA_norm.txt"
out_heat <- "Figure3C_TE_piRNA_CPM_heatmap.pdf"

### Open files ###
piRNA_CPM_tab <- fread(file.path(tables_dir, piRNA_CPM_file))
piRNA_CPM_tab[is.na(piRNA_CPM_tab)] <- log2(0.01)   # no reads -> same floor as zero counts

piRNA_CPM_mat <- as.matrix(piRNA_CPM_tab[,-1], rownames = piRNA_CPM_tab$TE)
piRNA_CPM_mat_t <- t(piRNA_CPM_mat)
rownames(piRNA_CPM_mat_t) <- gsub("_", " ", rownames(piRNA_CPM_mat_t))

### Heatmap ###
col_fun <- colorRamp2(
  c(-5, 0, 20),
  c("black", "white", "red")
)

hmap_flipped <- Heatmap(
  piRNA_CPM_mat_t,
  col = col_fun,
  na_col = "black",
  cluster_rows = FALSE,              # rows are samples
  cluster_columns = TRUE,            # columns are TEs
  row_names_side = "left",           # sample names
  row_names_rot = 0,
  show_column_names = FALSE,         # TE names not shown
  heatmap_legend_param = list(
    at = c(-5, 0, 10, 20),
    labels = c("no counts", "0", "10", "20"),
    color_bar = "continuous",
    direction = "vertical",
    legend_width = unit(6, "cm"),
    title = "log2 CPM",
    title_gp = gpar(fontsize = 9, fontface = "bold")
  )
)

pdf(paste0(out_dir, out_heat), width = 12, height = 3)
draw(hmap_flipped)
dev.off()
