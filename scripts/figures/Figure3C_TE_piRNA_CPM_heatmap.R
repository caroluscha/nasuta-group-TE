# Figure 3C: heatmap of piRNAs mapped to TEs (log2 CPM)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/piRNA_CPM_heatmap.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"

### File Names ###
piRNA_CPM_file <- "TE_piRNA_CPM_avgs_miRNA_norm.txt"
out_heat <- "TE_piRNA_CPM_heat.pdf"

###Open files###
piRNA_CPM_tab <- fread(file.path(tables_dir, piRNA_CPM_file))
piRNA[is.na(piRNA_CPM_tab)] <- log2(0.01)

piRNA_CPM_mat <- as.matrix(piRNA_CPM_tab[,-1], rownames = piRNA_CPM_tab$TE)
piRNA_CPM_mat_t <- t(piRNA_CPM_mat)
rownames(piRNA_CPM_mat_t) <- gsub("_", " ", rownames(piRNA_CPM_mat_t))

piRNA_CPM_values <- as.vector(piRNA_CPM_mat)

ggplot(data.frame(value = piRNA_CPM_values), aes(x = value)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "black") +
  scale_x_continuous(
    breaks = seq(-15, 15, by = 2.5)  # adjust range and interval as needed
  ) +
  theme_classic() +
  labs(
    title = "Distribution of log2(piRNA CPM)",
    x = "log2(CPM)",
    y = "Count"
  )

col_fun <- colorRamp2(
  c(-5, 0, 20),
  c("black", "white", "red")
)

hmap_flipped <- Heatmap(
  piRNA_CPM_mat_t,
  col = col_fun,
  na_col = "black",
  cluster_rows = FALSE,              # rows are now samples
  cluster_columns = TRUE,           # columns are now TEs
  row_names_side = "left",          # sample names
  row_names_rot = 0,
  show_column_names = FALSE,        # TE names usually not shown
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

hmap_flipped

pdf(paste0(out_dir, out_heat), width = 12, height = 3)
draw(hmap_flipped)
dev.off()
