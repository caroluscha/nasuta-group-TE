# Figure S7: Spearman correlation of TE piRNA CPM between all small RNA-seq replicates (318 TEs)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/piRNA_heat_cor.R
# Input:  reference/tables/TE_piRNA_CPM_repss_miRNA_norm.txt   (small-rna-seq/scripts/10_srnaseq_make_TE_piRNA_CPM_table.R)
# Output: plots/FigureS7_smallRNA_replicate_correlation.pdf
library(data.table)
library(ComplexHeatmap)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
CPM_file <- "TE_piRNA_CPM_repss_miRNA_norm.txt"
out_name <- "FigureS7_smallRNA_replicate_correlation.pdf"

### Open files ###
CPM_tab <- fread(paste0(tables_dir, CPM_file))
CPM_mat <- as.matrix(CPM_tab[,-1])
rownames(CPM_mat) <- CPM_tab[[1]]

### Replicate correlation heatmap ###
CPM_mat.cor <- cor(CPM_mat, method = "spearman", use = "complete.obs")

CPM_cor_heat <- Heatmap(CPM_mat.cor,
                        name = "Spearman\ncorrelation",
                        cluster_rows = TRUE,
                        cluster_columns = TRUE,
                        show_row_dend = TRUE,
                        show_column_dend = F,
                        row_names_side = "left",
                        column_names_side = "top",
                        column_names_rot = 45)

pdf(paste0(out_dir, out_name), width = 8, height = 6)
draw(CPM_cor_heat)
dev.off()
