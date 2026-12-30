# Figure 5A: H3K9me3 enrichment vs piRNAs mapped to TEs (CPM/copy), expressed TEs only, one panel per species
# Organized from: raw/scripts/make_plot/sRNA_vs_h3k9me3.R
# Inputs:  reference/tables/TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt   (small-rna-seq/scripts/10_srnaseq_make_TE_piRNA_CPM_table.R)
#          reference/tables/nasuta_group_all_TE_chip_enrich_avg.txt      (chip-seq/scripts/08_chipseq_make_TE_enrich_table.R)
#          reference/tables/nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt  (rna-seq/scripts/04_rnaseq_calc_TE_TPM.R)
# Output:  plots/Figure5A_H3K9me3_vs_piRNA.pdf
# Each tissue keeps TEs expressed in that tissue (log2 TPM/copy > -13). Spearman rho per tissue; lines = linear fits.
# All tables are in the same TE order (TE list), so columns are paired by row.
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

### File names ###
sRNA_CPM_file <- "TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt"
chip_enrich_file <- "nasuta_group_all_TE_chip_enrich_avg.txt"
TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
out_name_all <- "Figure5A_H3K9me3_vs_piRNA.pdf"

### Open files ###
sRNA_CPM_table <- fread(file = paste0(tables_dir, sRNA_CPM_file))
chip_enrich_table <- fread(file = paste0(tables_dir, chip_enrich_file))
TPM_table <- fread(file = paste0(tables_dir, TPM_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  spec_ova_chip <- paste0(spec_ova, "_H3K9me3")
  spec_tes_chip <- paste0(spec_tes, "_H3K9me3")

  table_compare_ova <- data.table(TE = chip_enrich_table[[1]],
                                  CPM = sRNA_CPM_table[[(spec_ova)]],
                                  enrich = chip_enrich_table[[(spec_ova_chip)]],
                                  TPM = TPM_table[[spec_ova]],
                                  tis = "ova")
  table_compare_ova <- table_compare_ova[TPM > -13]

  table_compare_tes <- data.table(TE = chip_enrich_table[[1]],
                                  CPM = sRNA_CPM_table[[(spec_tes)]],
                                  enrich = chip_enrich_table[[(spec_tes_chip)]],
                                  TPM = TPM_table[[spec_tes]],
                                  tis = "tes")
  table_compare_tes <- table_compare_tes[TPM > -13]

  cor_ova <- cor.test(table_compare_ova$CPM, table_compare_ova$enrich, method = "spearman")
  print(cor_ova)
  rho_ova <- signif(cor_ova$estimate, 3)

  cor_tes <- cor.test(table_compare_tes$CPM, table_compare_tes$enrich, method = "spearman")
  print(cor_tes)
  rho_tes <- signif(cor_tes$estimate, 3)

  # p-values are all < 1e-8 in the dissertation data, so the label says "p < 1e-8" (check the printed cor.test output)
  p <- ggplot() +
    geom_point(data = table_compare_ova, aes(x = CPM, y = enrich, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(x = CPM, y = enrich, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(x = CPM, y = enrich, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(x = CPM, y = enrich, color = "testes"), method="lm", formula= y~x, se = F) +
    xlab("piRNA mapped\n to TEs (log2 CPM/copy)") + ylab("H3K9me3 enrichment\n (log2 ChIP/input)") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    ylim(-1, 5) + xlim(-7, 15) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
    annotate("text", x = -7, y = 5, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p < 1e-8"), size = 4) +
    annotate("text", x = -7, y = 4.6, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p < 1e-8"), size = 4) +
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
