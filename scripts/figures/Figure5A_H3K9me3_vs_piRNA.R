# Figure 5A: H3K9me3 enrichment vs piRNAs mapped to TEs
# Organized from: raw/scripts/make_plot/sRNA_vs_h3k9me3.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)
library(patchwork)
library(scales)

### Directories ###
tables_dir <- "../../reference/tables/"
TE_list_dir <- "../../reference/te_consensus/"
metadata_dir <- "../../reference/metadata/"
saf_dir <- "../../reference/annotations/"
out_plots_dir <- "../../plots/"

### File names ###
sRNA_CPM_file <- "TE_piRNA_CPM_gcov_norm_avgs.txt"
#piRNA_CPM_reps_files <- list.files()
chip_enrich_file <- "nasuta_group_all_TE_no044_chip_enrich_avg.txt"
TPM_file             <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
# win <- "full"
# sRNA_CPM_file <- paste0("nasuta_group_", win, "_TE_sRNA_CPM_avg.txt")
# chip_enrich_file <- paste0("nasuta_group_", win, "_TE_h3k9me3e_enrich_avg.txt")

express_bias_files <- list.files(path = tables_dir, pattern = "bias")
out_name_all <- "TE_sRNA_vs_h3k9me3_miRNA_norm_expressTEonly_dot_v3.pdf"

### Open files ###
sRNA_CPM_table <- fread(file = paste0(tables_dir, sRNA_CPM_file))
chip_enrich_table <- fread(file = paste0(tables_dir, chip_enrich_file))
TPM_table            <- fread(file = paste0(tables_dir, TPM_file))

### Define tables, lists, and variables ###
species_tissue <- colnames(chip_enrich_table)[-1] %>% sub(pattern = "_H3K9me3", replacement = "")
species_tissue_full <- c("D. albomicans ovaries", "D. albomicans testes",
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
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  spec_ova_chip <- paste0(spec_ova, "_H3K9me3")
  spec_tes_chip <- paste0(spec_tes, "_H3K9me3")

  species_label <- grep(x = species_full,  pattern = spec, value = T)

  table_compare_ova <- data.table(TE = chip_enrich_table[[1]],
                                  CPM = sRNA_CPM_table[[(spec_ova)]],
                                  enrich = chip_enrich_table[[(spec_ova_chip)]],
                                  TPM       = TPM_table[[spec_ova]],
                                  tis = "ova")

  table_compare_ova <- table_compare_ova[TPM > -13]

  table_compare_tes <- data.table(TE = chip_enrich_table[[1]],
                                  CPM = sRNA_CPM_table[[(spec_tes)]],
                                  enrich = chip_enrich_table[[(spec_tes_chip)]],
                                  TPM       = TPM_table[[spec_tes]],
                                  tis = "tes")
  table_compare_tes <- table_compare_tes[TPM > -13]

  table_compare <- rbind(table_compare_ova, table_compare_tes)
  cor_ova <- cor.test(table_compare_ova$CPM, table_compare_ova$enrich, method = "spearman")
  print(cor_ova)

  rho_ova <- signif(cor_ova$estimate, 3)
  pval_ova <- scientific(cor_ova$p.value, digits = 3)

  cor_tes <- cor.test(table_compare_tes$CPM, table_compare_tes$enrich, method = "spearman")
  print(cor_tes)

  rho_tes <- signif(cor_tes$estimate, 3)
  pval_tes <- format(cor_tes$p.value, digits = 4, scientific = T)

  p <- ggplot() +
    geom_point(data = table_compare_ova, aes(x = CPM, y = enrich, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(x = CPM, y = enrich, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(x = CPM, y = enrich, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(x = CPM, y = enrich, color = "testes"), method="lm", formula= y~x, se = F) +
    xlab("piRNA mapped\n to TEs (log2 CPM/copy)") + ylab("H3K9me3 enrichment\n (log2 ChIP/input)") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    #geom_text(aes(x = -6, y = 6, label = species_label, , fontface = "italic"), hjust = 0, size = 10) +
    ylim(-1, 5) + xlim(-7, 15) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
    annotate("text", x = -7, y = 5, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p < 1e-8"), size = 4) +
    annotate("text", x = -7, y = 4.6, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p < 1e-8"), size = 4) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),       # <-- increase box size
          legend.text = element_text(size = 20))
  p
  plot_list[[i]] <- p
  # output_file <- paste0(out_plots_dir,spec,"_", win, "_TE_h3k9me3_vs_piRNA_dot.png")
  #output_file <- paste0(out_plots_dir,spec,"_ova_tes_all_TE_h3k9me3_vs_piRNA_dot.png")
  #png(filename = output_file, height = 600, width = 600)
  #print(p)
  #dev.off()

}
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &  # <-- ADDED: combine + share legend
  theme(legend.position = "right"
  )

ggsave(paste0(out_plots_dir, out_name_all),
       plot = final_plot,
       width = 25, height = 5, units = "in", device = "pdf"
)

# for (spec_tis in species_tissue) {
#
#   spec <- sub(x = spec_tis, pattern = "_.*",  replacement = "")
#   tis <- sub(x = spec_tis, pattern = ".*_",  replacement = "")
#   species_tissue_label <- grep(x = species_full,  pattern = spec, value = T) |> grep(pattern = tis, value = T)
#   spec_tis_chip <- paste0(spec_tis,"_H3K9me3")
#
#   table_compare <- data.table(TE = sRNA_CPM_table[[1]])
#
#   sRNA_CPM <- sRNA_CPM_table[[(spec_tis)]]
#   chip_enrich <- chip_enrich_table[[(spec_tis_chip)]]
#
#   express_bias_file <- grep(x = express_bias_files, pattern = spec, value = T) %>%
#     grep(pattern = "mbias", value = T) %>% grep(pattern = "sRNA", value = T, invert = T)
#   m_express_bias_TE <- fread(file = paste0(tables_dir, express_bias_file))[[1]]
#
#   table_compare[, "enrich" := chip_enrich]
#   table_compare[, "CPM" := sRNA_CPM]
#   mbias_table <- table_compare %>% filter(TE %in% m_express_bias_TE)
#
#   p <- ggplot() +
#     geom_point(data = table_compare, aes(x = CPM, y = enrich)) +
#     geom_point(data = mbias_table, aes(x = CPM, y = enrich, color = "male bias TEs")) +
#     geom_smooth(data = mbias_table, aes(x = CPM, y = enrich),method = "lm", formula = y~x, color = "blue",se = F)+
#     geom_smooth(data = table_compare, aes(x = CPM, y = enrich), method="lm", formula= y~x, color = "black", se = F) +
#     xlab("piRNA/siRNA mapped to TEs (log2 CPM)") + ylab("H3K9me3 enrichment (log2 ChIP/input)") +
#     scale_colour_manual(values = c("blue"), name = NULL) +
#     geom_text(aes(x = -6, y = 6, label = species_tissue_label, , fontface = "italic"), hjust = 0, size = 5) +
#     ylim(-3, 6) + xlim(-6, 15) +
#     theme_classic() +
#     theme(legend.position = "inside",
#           legend.position.inside = c(.88, .95),
#           legend.box.background = element_rect(colour = "black"),
#           legend.background = element_blank())
#
#   p
#   output_file <- paste0(out_plots_dir,spec_tis,"_", win, "_TE_h3k9me3_vs_piRNA_dot.png")
#   png(filename = output_file, height = 600, width = 600)
#   print(p)
#   dev.off()
#
# }