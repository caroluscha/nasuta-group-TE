# Figure S1: Spearman correlation of TE expression (TPM) between all RNA-seq replicates (318 TEs)
# Organized from: raw/nasuta_group_TE_RNA/scripts/make_plots/RNA_express_reps_cor.R
# Input:  reference/tables/nasuta_group_TE_TPM_reps_all_TE_len_adj_star_feacou_gene_sum.txt   (rna-seq/scripts/04_rnaseq_calc_TE_TPM.R)
# Output: plots/FigureS1_RNAseq_replicate_correlation.pdf
library(data.table)
library(ComplexHeatmap)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
TPM_file <- "nasuta_group_TE_TPM_reps_all_TE_len_adj_star_feacou_gene_sum.txt"
out_name <- "FigureS1_RNAseq_replicate_correlation.pdf"

### Open files ###
TPM_tab <- fread(paste0(tables_dir, TPM_file))
TPM_mat <- as.matrix(TPM_tab[,-1])
rownames(TPM_mat) <- TPM_tab[[1]]

### Replicate correlation heatmap ###
TPM_mat.cor <- cor(TPM_mat, method = "spearman", use = "complete.obs")

TPM_cor_heat <- Heatmap(TPM_mat.cor,
                        name = "Spearman\ncorrelation",
                        cluster_rows = TRUE,
                        cluster_columns = TRUE,
                        show_row_dend = TRUE,
                        show_column_dend = F,
                        row_names_side = "left",
                        column_names_side = "top",
                        column_names_rot = 45)

pdf(paste0(out_dir, out_name), width = 8, height = 6)
draw(TPM_cor_heat)
dev.off()
