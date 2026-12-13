# Figure 5B: TE expression vs H3K9me3 enrichment
# Organized from: raw/scripts/make_plot/expression_vs_h3k9me3.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
TE_list_dir <- "../../reference/te_consensus/"
metadata_dir <- "../../reference/metadata/"
saf_dir <- "../../reference/annotations/"
out_plots_dir <- "../../plots/"

win <- "all_TE"

### File names ###
#chip_enrich_file <- "nasuta_group_TE_h3k9me3_enrich_avg.txt"
chip_enrich_file <- "nasuta_group_all_TE_no044_chip_enrich_avg.txt"
#chip_enrich_file <- paste0("nasuta_group_",win,"_TE_h3k9me3e_enrich_avg.txt")
#TPM_file <- "nasuta_group_TE_TPM_avg_TE_len_gcov_adj_geneTPM_sum.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_TE_len_adj_TEtrans.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_TE_len_adj_geneTPM_sum_TEtrans.txt"
#TPM_file <- paste0("nasuta_group_TE_TPM_avg_",win,"_TE_len_adj.txt")
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gcov_norm.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg.txt"
TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_TE_sum_gcov_norm.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_med_gcov_norm.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_TE_gene_sum_gcov_norm.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_TE_gene_sum.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_all_sum_gcov_norm.txt"
gcov_file <- "nasuta_group_TE_gcov.txt"

TPM_meta_file <- "rnaseq_metadata.tsv"
express_bias_files <- list.files(path = tables_dir, pattern = "bias")
out_name_all <- "TE_express_nozero_species_vs_h3k9me3_dot_v3.pdf"

### Open files ###
chip_enrich_table <- fread(file = paste0(tables_dir, chip_enrich_file))
TPM_table <- fread(file = paste0(tables_dir, TPM_file))
TPM_meta_table <- fread(paste0(metadata_dir, TPM_meta_file), header = F)
gcov_table <- fread(paste0(tables_dir,gcov_file))[,TE := sub(":", "_", TE)][order(match(TE, TPM_table$TE))]

### Define tables, lists, and variables
species_tissue <- unique(TPM_meta_table[[3]])
species_tissues_full <- c("D. albomicans ovaries", "D. albomicans testes",
                  "D. kepuluana ovaries", "D. kepuluana testes",
                  "D. nasuta ovaries", "D. nasuta testes",
                  "D. pallidifrons ovaries", "D. pallidifrons testes",
                  "D.s. sulfurigaster ovaries", "D.s. sulfurigaster testes")
species <- c("alb", "nas", "kep", "sul", "pal")
species_full <- c("D. albomicans","D. nasuta ", "D. kepuluana", "D.s. sulfurigaster","D. pallidifrons")
plot_list <- list()

i <- 2
for (i in seq_along(species)) {
  spec <- species[i]
  print(spec)
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  spec_ova_chip <- paste0(spec_ova, "_H3K9me3")
  spec_tes_chip <- paste0(spec_tes, "_H3K9me3")

  table_compare_ova <- data.table(TE = chip_enrich_table[[1]],
                                  #TPM = TPM_table[[(spec_ova)]] - gcov_table[[(spec_ova)]],
                                  TPM = TPM_table[[(spec_ova)]],
                                  enrich = chip_enrich_table[[(spec_ova_chip)]],
                                  tis = "ova",
                                  TPM_offset = TPM_table[[(spec_ova)]] - log2(0.0001))
  table_compare_ova <- table_compare_ova[TPM > -13]

  table_compare_tes <- data.table(TE = chip_enrich_table[[1]],
                                  #TPM = TPM_table[[(spec_tes)]] - gcov_table[[(spec_tes)]],
                                  TPM = TPM_table[[(spec_tes)]],
                                  enrich = chip_enrich_table[[(spec_tes_chip)]],
                                  tis = "tes",
                                  TPM_offset = TPM_table[[(spec_tes)]] - log2(0.0001))
  table_compare_tes <- table_compare_tes[TPM > -13]

  # filter_table <- data.table(TE = chip_enrich_table[[1]],
  #                            ova_TPM = TPM_table[[(spec_ova)]],
  #                            tes_TPM = TPM_table[[(spec_tes)]])
  #
  # filter_table <- filter_table[ova_TPM > -13 | tes_TPM > -13 ]
  #
  # table_compare_ova <- table_compare_ova[TE %in% filter_table$TE]
  # table_compare_tes <- table_compare_tes[TE %in% filter_table$TE]
  #
  cor_ova <- cor.test(table_compare_ova$TPM, table_compare_ova$enrich, method = "spearman")
  rho_ova <- signif(cor_ova$estimate, 3)
  pval_ova <- format(cor_ova$p.value, digits = 4, scientific = T)

  cor_tes <- cor.test(table_compare_tes$TPM, table_compare_tes$enrich, method = "spearman")
  rho_tes <- signif(cor_tes$estimate, 3)
  pval_tes <-  format(cor_tes$p.value, digits = 4, scientific = T)

  species_label <- grep(x = species_full,  pattern = spec, value = T)

  table_compare <- rbind(table_compare_ova, table_compare_tes)

  # p <- ggplot() +
  #   geom_point(data = table_compare_ova, aes(y = TPM, x = enrich, color = "ovaries")) +
  #   geom_point(data = table_compare_tes, aes(y = TPM, x = enrich, color = "testes")) +
  #   geom_smooth(data = table_compare_ova, aes(y = TPM, x = enrich, color = "ovaries"), method = "lm", formula = y~x, se = F)+
  #   geom_smooth(data = table_compare_tes, aes(y = TPM, x = enrich, color = "testes"), method="lm", formula= y~x, se = F) +
  #   ylab("TE expression (log2 TPM)") + xlab("H3K9me3 enrichment\n (log2 ChIP/input)") +
  #   scale_colour_manual(values = c("red","blue"), name = NULL) +
  #   #geom_text(aes(x = -15, y = 6, label = species_label, , fontface = "italic"), hjust = 0, size = 10) +
  #   xlim(-3, 6) + ylim(-15, 10) +
  #   theme_classic() +
  #   theme(axis.title = element_text(size = 18),
  #         axis.text = element_text(size = 15),
  #         legend.position = "right",
  #         legend.key.size = unit(1.2, "cm"),       # <-- increase box size
  #         legend.text = element_text(size = 14))

  # p <- ggplot() +
  #   geom_point(data = table_compare_ova, aes(y = TPM_offset, x = enrich, color = "ovaries")) +
  #   geom_point(data = table_compare_tes, aes(y = TPM_offset, x = enrich, color = "testes")) +
  #   geom_smooth(data = table_compare_ova, aes(y = TPM_offset, x = enrich, color = "ovaries"), method = "lm", formula = y~x, se = F)+
  #   geom_smooth(data = table_compare_tes, aes(y = TPM_offset, x = enrich, color = "testes"), method="lm", formula= y~x, se = F) +
  #   ylab("TE expression (log2 TPM)") + xlab("H3K9me3 enrichment\n (log2 ChIP/input)") +
  #   scale_colour_manual(values = c("red","blue"), name = NULL) +
  #   #geom_text(aes(x = -15, y = 6, label = species_label, , fontface = "italic"), hjust = 0, size = 10) +
  #   xlim(-3, 6) + #coord_cartesian(ylim = c(0, 15)) +
  #   theme_classic() +
  #   theme(axis.title = element_text(size = 18),
  #         axis.text = element_text(size = 15),
  #         legend.position = "right",
  #         legend.key.size = unit(1.2, "cm"),       # <-- increase box size
  #         legend.text = element_text(size = 14))
  p <- ggplot() +
    geom_point(data = table_compare_ova, aes(y = TPM, x = enrich, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(y = TPM, x = enrich, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(y = TPM, x = enrich, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(y = TPM, x = enrich, color = "testes"), method="lm", formula= y~x, se = F) +
    ylab("TE expression\n(log2 TPM/copy)") + xlab("H3K9me3 enrichment\n (log2 ChIP/input)") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    #geom_text(aes(x = -15, y = 6, label = species_label, , fontface = "italic"), hjust = 0, size = 10) +
    xlim(-3, 6) + coord_cartesian(ylim = c(-14, 15)) +
    annotate("text", x = -3, y = 15, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p = ", pval_ova), size = 4) +
    annotate("text", x = -3, y = 13.5, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p = ", pval_tes), size = 4) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),       # <-- increase box size
          legend.text = element_text(size = 20))

  p
  plot_list[[i]] <- p
  output_file <- paste0(out_plots_dir,spec,"_ova_tes_",win,"_TE_express_nozero_vs_h3k9me3_dot_v0.pdf")

}

final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &  # <-- ADDED: combine + share legend
  theme(legend.position = "right"
  )
final_plot

ggsave(paste0(out_plots_dir, out_name_all),
       plot = final_plot,
       width = 25, height = 5, units = "in", device = "pdf"
)

