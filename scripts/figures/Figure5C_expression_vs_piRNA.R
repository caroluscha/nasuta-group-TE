# Figure 5C: TE expression vs piRNAs mapped to TEs
# Organized from: raw/scripts/make_plot/sRNA_vs_expression.R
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
#sRNA_CPM_file <- "nasuta_group_TE_sRNA_CPM_avg.txt"
sRNA_CPM_file <- "TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt"
TPM_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
#TPM_file <- "nasuta_group_TE_TPM_avg_TE_len_gcov_adj_geneTPM_sum.txt"
#win <- "fragment"
#sRNA_CPM_file <- paste0("nasuta_group_", win, "_TE_sRNA_CPM_avg.txt")
#TPM_file <- paste0("nasuta_group_TE_TPM_avg_",win,"_TE_len_adj.txt")
TPM_meta_file <- "rnaseq_metadata.tsv"
express_bias_files <- list.files(path = tables_dir, pattern = "bias")
out_name_all <- "TE_piRNA_vs_expression_nozero_withinspecies_miRNA_norm_dot_v3.pdf"

###open files
sRNA_CPM_table <- fread(file = paste0(tables_dir, sRNA_CPM_file))
TPM_table <- fread(file = paste0(tables_dir, TPM_file))
TPM_meta_table <- fread(paste0(metadata_dir, TPM_meta_file), header = F)

###define tables, lists, and variables
species_tissue <- unique(TPM_meta_table[[3]])
species_tissue_full <- c("D. albomicans ovaries", "D. albomicans testes",
                  "D. kepuluana ovaries", "D. kepuluana testes",
                  "D. nasuta ovaries", "D. nasuta testes",
                  "D. pallidifrons ovaries", "D. pallidifrons testes",
                  "D.s. sulfurigaster ovaries", "D.s. sulfurigaster testes")

species <- c("alb", "nas", "kep", "sul", "pal")
species_full <- c("D. albomicans","D. nasuta ", "D. kepuluana", "D.s. sulfurigaster","D. pallidifrons")
plot_list <- list()

i <- 1
# spec_tis <- species_tissue[i]
for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  table_compare_ova <- data.table(TE = sRNA_CPM_table[[1]],
                                  TPM = TPM_table[[(spec_ova)]],
                                  CPM = sRNA_CPM_table[[(spec_ova)]],
                                  tis = "ova")
  #table_compare_ova_noexpress <- table_compare_ova[TPM <= -13.287712]
  #print(paste0(nrow(table_compare_ova_noexpress), " out of ", nrow(table_compare_ova), " TEs with no expression for ", spec_ova))
  #table_compare_ova <- table_compare_ova[TPM > -13.287712]

  table_compare_tes <- data.table(TE = sRNA_CPM_table[[1]],
                                  TPM = TPM_table[[(spec_tes)]],
                                  CPM = sRNA_CPM_table[[(spec_tes)]],
                                  tis = "tes")
  #table_compare_tes_noexpress <- table_compare_tes[TPM <= -13.287712]
  #print(paste0(nrow(table_compare_tes_noexpress), " out of ", nrow(table_compare_tes), " TEs with no expression for ", spec_tes))
  #table_compare_tes <- table_compare_tes[TPM > -13.287712]

  filter_table <- data.table(TE = sRNA_CPM_table[[1]],
                             ova_TPM = TPM_table[[(spec_ova)]],
                             tes_TPM = TPM_table[[(spec_tes)]])

  filter_table <- filter_table[ova_TPM > -13 | tes_TPM > -13 ]

  table_compare_ova <- table_compare_ova[TE %in% filter_table$TE]
  table_compare_tes <- table_compare_tes[TE %in% filter_table$TE]
  table_compare <- rbind(table_compare_ova, table_compare_tes)

  cor_ova <- cor.test(table_compare_ova$CPM, table_compare_ova$TPM, method = "spearman")
  rho_ova <- signif(cor_ova$estimate, 3)
  pval_ova <- scientific(cor_ova$p.value, digits = 3)

  cor_tes <- cor.test(table_compare_tes$CPM, table_compare_tes$TPM, method = "spearman")
  rho_tes <- signif(cor_tes$estimate, 3)
  pval_tes <- format(cor_tes$p.value, digits = 4, scientific = T)

  species_label <- grep(x = species_full,  pattern = spec, value = T)

  p <- ggplot() +

    geom_point(data = table_compare_ova, aes(y = TPM, x = CPM, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(y = TPM, x = CPM, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(y = TPM, x = CPM, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(y = TPM, x = CPM, color = "testes"), method="lm", formula= y~x, se = F) +
    ylab("TE expression\n(log2 TPM/copy)") + xlab("piRNA mapped to\nTEs (log2 CPM/copy)") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
    #geom_text(aes(x = -15, y = 15, label = species_label, , fontface = "italic"), hjust = 0, size = 10) +
    annotate("text", x = -10, y = 15, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p = ", pval_ova), size = 4) +
    annotate("text", x = -10, y = 13, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p = ", pval_tes), size = 4) +
    xlim(-10, 15) + ylim(-15, 15) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),       # <-- increase box size
          legend.text = element_text(size = 20))
  p
  plot_list[[i]] <- p

  #output_file <- paste0(out_plots_dir,spec,"_ova_tes_all_TEexpress_vs_piRNA_dot.png")
  #output_file <- paste0(out_plots_dir,spec,"_", win, "_TEexpress_vs_piRNA_dot.png")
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
#
#   table_compare <- data.table(TE = sRNA_CPM_table[[1]])
#
#   sRNA_CPM <- sRNA_CPM_table[[(spec_tis)]]
#   TPM <- TPM_table[[(spec_tis)]]
#
#
#   express_bias_file <- grep(x = express_bias_files, pattern = spec, value = T) %>%
#     grep(pattern = "mbias", value = T) %>% grep(pattern = "sRNA", value = T, invert = T)
#   m_express_bias_TE <- fread(file = paste0(tables_dir, express_bias_file))[[1]]
#   table_compare[, "TPM" := TPM]
#   table_compare[, "CPM" := sRNA_CPM]
#   mbias_table <- table_compare %>% filter(TE %in% m_express_bias_TE)
#
#
#   p <- ggplot() +
#     geom_point(data = table_compare, aes(x = TPM, y = CPM)) +
#     geom_point(data = mbias_table, aes(x = TPM, y = CPM, color = "male bias TEs")) +
#     geom_smooth(data = mbias_table, aes(x = TPM, y = CPM),method = "lm", formula = y~x, color = "blue",se = F)+
#     geom_smooth(data = table_compare, aes(x = TPM, y = CPM), method="lm", formula= y~x, color = "black", se = F) +
#     xlab("TE expression (log2 TPM)") + ylab("piRNA/siRNA mapped to TEs (log2 CPM)") +
#     scale_colour_manual(values = c("blue"), name = NULL) +
#     geom_text(aes(x = -15, y = 15, label = species_tissue_label, , fontface = "italic"), hjust = 0, size = 5) +
#     #ylim(-10, 15) + xlim(-15, 10) +
#     theme_classic() +
#     theme(legend.position = "inside",
#           legend.position.inside = c(.88, .95),
#           legend.box.background = element_rect(colour = "black"),
#           legend.background = element_blank())
#   p
#   output_file <- paste0(out_plots_dir,spec_tis,"_", win, "_TEexpress_vs_piRNA_dot.png")
#   png(filename = output_file, height = 600, width = 600)
#   print(p)
#   dev.off()
#
# }
