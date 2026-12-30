# Figure 5C: TE expression (TPM/copy) vs piRNAs mapped to TEs (CPM/copy), expressed TEs only, one panel per species
# Organized from: raw/scripts/make_plot/sRNA_vs_expression.R
# Inputs:  reference/tables/TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt   (small-rna-seq/scripts/10_srnaseq_make_TE_piRNA_CPM_table.R)
#          reference/tables/nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt  (rna-seq/scripts/04_rnaseq_calc_TE_TPM.R)
# Output:  plots/Figure5C_expression_vs_piRNA.pdf
# Each tissue keeps TEs expressed in that tissue (log2 TPM/copy > -13), as in 5A and 5B; this reproduces the
# dissertation rho values. Spearman rho and p per tissue; lines = linear fits.
# Both tables are in the same TE order (TE list), so columns are paired by row.
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

### File names ###
sRNA_CPM_file <- "TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt"
TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
out_name_all <- "Figure5C_expression_vs_piRNA.pdf"

### Open files ###
sRNA_CPM_table <- fread(file = paste0(tables_dir, sRNA_CPM_file))
TPM_table <- fread(file = paste0(tables_dir, TPM_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  table_compare_ova <- data.table(TE = sRNA_CPM_table[[1]],
                                  TPM = TPM_table[[(spec_ova)]],
                                  CPM = sRNA_CPM_table[[(spec_ova)]],
                                  tis = "ova")
  table_compare_ova <- table_compare_ova[TPM > -13]

  table_compare_tes <- data.table(TE = sRNA_CPM_table[[1]],
                                  TPM = TPM_table[[(spec_tes)]],
                                  CPM = sRNA_CPM_table[[(spec_tes)]],
                                  tis = "tes")
  table_compare_tes <- table_compare_tes[TPM > -13]

  cor_ova <- cor.test(table_compare_ova$CPM, table_compare_ova$TPM, method = "spearman")
  rho_ova <- signif(cor_ova$estimate, 3)
  pval_ova <- scientific(cor_ova$p.value, digits = 3)

  cor_tes <- cor.test(table_compare_tes$CPM, table_compare_tes$TPM, method = "spearman")
  rho_tes <- signif(cor_tes$estimate, 3)
  pval_tes <- format(cor_tes$p.value, digits = 4, scientific = T)

  p <- ggplot() +
    geom_point(data = table_compare_ova, aes(y = TPM, x = CPM, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(y = TPM, x = CPM, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(y = TPM, x = CPM, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(y = TPM, x = CPM, color = "testes"), method="lm", formula= y~x, se = F) +
    ylab("TE expression\n(log2 TPM/copy)") + xlab("piRNA mapped to\nTEs (log2 CPM/copy)") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
    annotate("text", x = -10, y = 15, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p = ", pval_ova), size = 4) +
    annotate("text", x = -10, y = 13, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p = ", pval_tes), size = 4) +
    xlim(-10, 15) + ylim(-15, 15) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 20))
  plot_list[[i]] <- p
}

### Combine species panels (shared legend) and save ###
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_plots_dir, out_name_all),
       plot = final_plot,
       width = 25, height = 5, units = "in", device = "pdf"
)
