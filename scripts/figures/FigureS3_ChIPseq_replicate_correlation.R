# Figure S3: Spearman correlation of TE H3K9me3 / H3 enrichment between all ChIP-seq replicates (318 TEs)
# Organized from: raw/nasuta_group_TE_chip/scripts/make_plot/chip_reps_cor.R
# Input:  reference/tables/nasuta_group_all_TE_chip_enrich_reps.txt   (chip-seq/scripts/08_chipseq_make_TE_enrich_table.R)
# Output: plots/FigureS3_ChIPseq_replicate_correlation.pdf
# alb testes H3 rep1 and rep3 failed and are left out; rep2 is relabeled rep1 (as in the dissertation figure).
library(data.table)
library(ComplexHeatmap)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
enrich_reps_file <- "nasuta_group_all_TE_chip_enrich_reps.txt"
out_name <- "FigureS3_ChIPseq_replicate_correlation.pdf"

### Open files ###
enrich_reps_tab <- fread(paste0(tables_dir, enrich_reps_file))

# leave out the alb testes H3 ChIPs that didn't work
col_names <- colnames(enrich_reps_tab)
col_names <- col_names[!col_names %in% c("alb_tes_H3_rep1", "alb_tes_H3_rep3")]
enrich_reps_tab <- enrich_reps_tab[, ..col_names]
setnames(enrich_reps_tab, old = "alb_tes_H3_rep2", new = "alb_tes_H3_rep1")

enrich_reps_mat <- as.matrix(enrich_reps_tab[,-1])
rownames(enrich_reps_mat) <- enrich_reps_tab[[1]]

### Replicate correlation heatmap ###
enrich_reps_mat.cor <- cor(enrich_reps_mat, method = "spearman")

enr_cor_heat <- Heatmap(enrich_reps_mat.cor,
                        name = "Spearman\ncorrelation",
                        cluster_rows = TRUE,
                        cluster_columns = TRUE,
                        show_row_dend = TRUE,
                        show_column_dend = F,
                        row_names_side = "left",
                        column_names_side = "top",
                        column_names_rot = 45)

pdf(paste0(out_dir, out_name), width = 14, height = 10)
draw(enr_cor_heat)
dev.off()
