# Figure 5B: TE expression (TPM/copy) vs H3K9me3 enrichment, expressed TEs only, one panel per species
# Organized from: raw/scripts/make_plot/expression_vs_h3k9me3.R
# Inputs:  reference/tables/nasuta_group_all_TE_chip_enrich_avg.txt      (chip-seq/scripts/08_chipseq_make_TE_enrich_table.R)
#          reference/tables/nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt  (rna-seq/scripts/04_rnaseq_calc_TE_TPM.R)
# Output:  plots/Figure5B_expression_vs_H3K9me3.pdf
# Each tissue keeps TEs expressed in that tissue (log2 TPM/copy > -13). Spearman rho and p per tissue; lines = linear fits.
# Both tables are in the same TE order (TE list), so columns are paired by row.
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

### File names ###
chip_enrich_file <- "nasuta_group_all_TE_chip_enrich_avg.txt"
TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
out_name_all <- "Figure5B_expression_vs_H3K9me3.pdf"

### Open files ###
chip_enrich_table <- fread(file = paste0(tables_dir, chip_enrich_file))
TPM_table <- fread(file = paste0(tables_dir, TPM_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  print(spec)
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  spec_ova_chip <- paste0(spec_ova, "_H3K9me3")
  spec_tes_chip <- paste0(spec_tes, "_H3K9me3")

  table_compare_ova <- data.table(TE = chip_enrich_table[[1]],
                                  TPM = TPM_table[[(spec_ova)]],
                                  enrich = chip_enrich_table[[(spec_ova_chip)]],
                                  tis = "ova")
  table_compare_ova <- table_compare_ova[TPM > -13]

  table_compare_tes <- data.table(TE = chip_enrich_table[[1]],
                                  TPM = TPM_table[[(spec_tes)]],
                                  enrich = chip_enrich_table[[(spec_tes_chip)]],
                                  tis = "tes")
  table_compare_tes <- table_compare_tes[TPM > -13]

  cor_ova <- cor.test(table_compare_ova$TPM, table_compare_ova$enrich, method = "spearman")
  rho_ova <- signif(cor_ova$estimate, 3)
  pval_ova <- format(cor_ova$p.value, digits = 4, scientific = T)

  cor_tes <- cor.test(table_compare_tes$TPM, table_compare_tes$enrich, method = "spearman")
  rho_tes <- signif(cor_tes$estimate, 3)
  pval_tes <-  format(cor_tes$p.value, digits = 4, scientific = T)

  p <- ggplot() +
    geom_point(data = table_compare_ova, aes(y = TPM, x = enrich, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(y = TPM, x = enrich, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(y = TPM, x = enrich, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(y = TPM, x = enrich, color = "testes"), method="lm", formula= y~x, se = F) +
    ylab("TE expression\n(log2 TPM/copy)") + xlab("H3K9me3 enrichment\n (log2 ChIP/input)") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    xlim(-3, 6) + coord_cartesian(ylim = c(-14, 15)) +
    annotate("text", x = -3, y = 15, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p = ", pval_ova), size = 4) +
    annotate("text", x = -3, y = 13.5, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p = ", pval_tes), size = 4) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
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
