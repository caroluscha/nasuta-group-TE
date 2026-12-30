# Figure S11: piRNAs mapped to TEs (log2 CPM) vs TE copy number (log2 genomic DNA coverage), one panel per species
# Organized from: raw/scripts/make_plot/TE_gcov_vs_piRNA_CPM.R
# Inputs:  reference/tables/nasuta_group_TE_gcov.txt   (wgs/scripts/07_wgs_make_TE_cov_table.R; log2 TE coverage / median genome coverage)
#          reference/tables/TE_piRNA_CPM_avgs_miRNA_norm.txt   (small-rna-seq/scripts/10_srnaseq_make_TE_piRNA_CPM_table.R)
# Output:  plots/FigureS11_piRNA_vs_copy_number.pdf
# All 318 TEs. Spearman rho and p per tissue; lines = linear fits. The y values are not divided by copy number
# (the dissertation figure uses log2 CPM); this reproduces the printed rho values.
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

### File names ###
gcov_file <- "nasuta_group_TE_gcov.txt"
y_file <- "TE_piRNA_CPM_avgs_miRNA_norm.txt"
out_name_all <- "FigureS11_piRNA_vs_copy_number.pdf"

### Open files ###
gcov_table <- fread(file.path(tables_dir, gcov_file))[, TE := sub(":", "_", TE)]
y_table <- fread(file.path(tables_dir, y_file))
gcov_table <- gcov_table[order(match(TE, y_table$TE))]   # same TE order as the y table

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  print(spec)
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  table_compare_ova <- data.table(TE = y_table[[1]],
                                  y = y_table[[(spec_ova)]],
                                  gcov = gcov_table[[(spec_ova)]],
                                  tis = "ova")
  cor_ova <- cor.test(table_compare_ova$y, table_compare_ova$gcov, method = "spearman")
  print(cor_ova)
  rho_ova <- signif(cor_ova$estimate, 3)
  pval_ova <- format(cor_ova$p.value, digits = 4, scientific = T)

  table_compare_tes <- data.table(TE = y_table[[1]],
                                  y = y_table[[(spec_tes)]],
                                  gcov = gcov_table[[(spec_tes)]],
                                  tis = "tes")
  cor_tes <- cor.test(table_compare_tes$y, table_compare_tes$gcov, method = "spearman")
  print(cor_tes)
  rho_tes <- signif(cor_tes$estimate, 3)
  pval_tes <- format(cor_tes$p.value, digits = 4, scientific = T)

  p <- ggplot() +
    geom_point(data = table_compare_ova, aes(y = y, x = gcov, color = "ovaries")) +
    geom_point(data = table_compare_tes, aes(y = y, x = gcov, color = "testes")) +
    geom_smooth(data = table_compare_ova, aes(y = y, x = gcov, color = "ovaries"), method = "lm", formula = y~x, se = F)+
    geom_smooth(data = table_compare_tes, aes(y = y, x = gcov, color = "testes"), method="lm", formula= y~x, se = F) +
    ylab("piRNA mapped to\nTEs (log2 CPM)") + xlab("log2 Genomic DNA coverage") +
    scale_colour_manual(values = c("red","blue"), name = NULL) +
    xlim(0, 13) + coord_cartesian(ylim = c(-7, 23)) +
    annotate("text", x = 0, y = 23, hjust = 0, label = paste0("Ovaries: rho = ", rho_ova, ", p = ", pval_ova), size = 4) +
    annotate("text", x = 0, y = 21.5, hjust = 0, label = paste0("Testes: rho = ", rho_tes, ", p = ", pval_tes), size = 4) +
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
