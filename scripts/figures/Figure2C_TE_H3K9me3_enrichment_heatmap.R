# Figure 2C: heatmap of H3K9me3 enrichment over each TE consensus in ovaries and testes of each species (TEs clustered)
# Run from scripts/figures/:  Rscript Figure2C_TE_H3K9me3_enrichment_heatmap.R
# Input:   reference/tables/nasuta_group_all_TE_no044_chip_enrich_avg.txt  (chip-seq/scripts/09_chipseq_make_TE_enrich_table.R)

library(dplyr)
library(data.table)
library(ComplexHeatmap)
library(circlize)
library(grid)

### --- File Paths (Relative paths from scripts/figures/) --- ###
enrich_tab_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)
enrich_tab_file <- "nasuta_group_all_TE_no044_chip_enrich_avg.txt"
out_file <- "Figure2C_TE_H3K9me3_enrichment_heatmap.pdf"

### --- Load Data --- ###
enrich_tab <- fread(file.path(enrich_tab_dir, enrich_tab_file))

species_tissue <- c("alb_ova", "alb_tes",
                    "nas_ova", "nas_tes",
                    "kep_ova", "kep_tes",
                    "sul_ova", "sul_tes",
                    "pal_ova", "pal_tes")
col_order <- paste0(species_tissue,"_H3K9me3")
col_labels <- sub("_", " ", species_tissue)

enrich_tab_me3 <- enrich_tab[,..col_order]
enrich_mat <- as.matrix(enrich_tab_me3)

### --- Color Function --- ###
col_fun <- colorRamp2(
  breaks = c(-6, 0, 6),
  colors = c("blue", "white", "red")
)

### --- Create Heatmap Object --- ###
bottom_anno <- HeatmapAnnotation(
  empty = anno_empty(height = unit(0, "mm"), border = FALSE)
)

top_anno <- HeatmapAnnotation(
  labels = anno_text(
    col_labels,
    rot = 60,
    just = c("left", "top"),
    gp = gpar(fontsize = 18),
    location = unit(0.1, "npc") - unit(1, "mm")
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 0), # hides the annotation title
  annotation_height = unit(1.2, "cm")
)
hmap <- Heatmap(
  enrich_mat,
  col = col_fun,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_column_names = FALSE,  # turn off default labels
  top_annotation = top_anno,  # custom labels
  bottom_annotation = bottom_anno,
  heatmap_legend_param = list(
    at = c(-6, 0, 6),
    labels = c("-6", "0", "6"),
    color_bar = "continuous",
    direction = "horizontal",
    legend_width = unit(6, "cm"),
    title = "H3K9me3 enrichment",
    title_gp = gpar(fontsize = 16, fontface = "bold")
  )
)

pdf(file.path(out_dir, out_file), width = 5, height = 20)
draw(hmap, heatmap_legend_side = "bottom",
     padding = unit(c(0, 0, 10, 6), "mm"))
dev.off()
