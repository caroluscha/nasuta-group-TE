# Figure 1A: heatmap of TE expression (log2 TPM) in ovaries and testes of each species,
# TEs clustered, with TE class annotation
# Run from scripts/figures/:  Rscript Figure1A_TE_expression_heatmap.R
# Inputs:  reference/tables/nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt  (rna-seq/scripts/04_rnaseq_calc_TE_TPM.R)
#          reference/te_consensus/nasuta_group_consesus_repeat_list.txt                       (reference/scripts/setup/04_make_TE_list.R)

library(dplyr)
library(data.table)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(gridExtra)

### Directories (Relative paths from scripts/figures/) ###
TPM_table_dir <- "../../reference/tables/"
TE_list_dir <- "../../reference/te_consensus/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
TPM_table_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt"
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
out_file <- "Figure1A_TE_expression_heatmap.pdf"

### Check for the TE list ###
if (!file.exists(file.path(TE_list_dir, TE_list_file))) {
  stop("Missing TE list. Make it first with: Rscript ../../reference/scripts/setup/04_make_TE_list.R")
}

### Open files ###
TE_list_tab <- fread(file.path(TE_list_dir,TE_list_file))
TPM_tab_avg <- fread(paste0(TPM_table_dir, TPM_table_file))
TE_list_tab[V2 == "unknown", V2 := "Unknown"]
TE_list_tab[V3 == "unknown", V3 := "Unknown"]
TE_list_tab[V2 == "Unknown" & (is.na(V3) | V3 == "" | V3 == "Unknown"), V3 := V2]

species_tissue <- c("alb ova", "alb tes",
                    "nas ova", "nas tes",
                    "kep ova", "kep tes",
                    "sul ova", "sul tes",
                    "pal ova", "pal tes")

col_labels <- sub(x = species_tissue, pattern = "_", replacement = " ")

heat_range <- c(-5, 0, 10)
col_fun <- colorRamp2(
  breaks = heat_range,
  colors = c("blue", "white", "red")
)

# rows = species_tissue, columns = TEs
TPM_mat_avg <- as.matrix(TPM_tab_avg[,-1], rownames = TPM_tab_avg$TE)
TPM_mat_avg_t <- t(TPM_mat_avg)

# TE class for each TE (bottom annotation)
te_class_vector <- TE_list_tab$V2
names(te_class_vector) <- TE_list_tab$V1
te_class_matched <- te_class_vector[colnames(TPM_mat_avg_t)]
class_levels <- unique(te_class_matched)
class_colors <- setNames(RColorBrewer::brewer.pal(n = length(class_levels), "Set2"), class_levels)

# Step 1: Bottom annotation — suppress legend here
bottom_anno <- HeatmapAnnotation(
  `TE Class` = te_class_matched,
  col = list(`TE Class` = class_colors),
  show_legend = FALSE,
  annotation_name_side = "left",
  show_annotation_name = TRUE,
  which = "column"
)

# 1. Create heatmap without drawing legends
hmap_t <- Heatmap(
  TPM_mat_avg_t,
  col = col_fun,
  cluster_columns = TRUE,
  cluster_rows = FALSE,
  show_column_names = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 12),
  bottom_annotation = bottom_anno,
  row_labels = col_labels,
  show_heatmap_legend = FALSE
)

# 2. Manually define heatmap legend
ht_legend <- Legend(
  title = "log2 TPM",
  at = heat_range,
  col_fun = col_fun,
  direction = "vertical",
  title_gp = gpar(fontsize = 12, fontface = "bold"),
  labels_gp = gpar(fontsize = 9)
)

# 3. Manually define TE Class legend
te_class_legend <- Legend(
  title = "TE Class",
  at = names(class_colors),
  legend_gp = gpar(fill = class_colors),
  title_gp = gpar(fontsize = 12, fontface = "bold"),
  labels_gp = gpar(fontsize = 9),
  ncol = 1
)

# 4. Combine legends into one stacked object
combined_legend <- packLegend(
  ht_legend,
  te_class_legend,
  direction = "vertical",
  gap = unit(5, "mm")
)

# 5. Capture heatmap and legend as grobs
ht_grob <- grid.grabExpr(draw(hmap_t, heatmap_legend_list = list(), annotation_legend_list = list()))
legend_grob <- grid.grabExpr(grid.draw(combined_legend))

# 6. Arrange heatmap + stacked legend side-by-side
pdf(paste0(out_dir, out_file), width = 12, height = 3)
grid.arrange(
  ht_grob,
  legend_grob,
  ncol = 2,
  widths = c(6, 0.45)
)
dev.off()
