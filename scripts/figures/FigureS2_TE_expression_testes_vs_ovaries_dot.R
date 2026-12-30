# Figure S2: TE expression in testes vs ovaries (log2 TPM), one panel per species
# Organized from: raw/nasuta_group_TE_RNA/scripts/make_plots/TPM_mvf_dot.R
# Input:  reference/tables/nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt   (rna-seq/scripts/04_rnaseq_calc_TE_TPM.R)
# Output: plots/FigureS2_TE_expression_testes_vs_ovaries_dot.pdf
# Testes/Ovaries bias = log2 TPM difference > 1 (dotted lines = diagonal +/- 1).
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
TPM_table_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt"

### Open files ###
TPM_tab_avg <- fread(paste0(tables_dir, TPM_table_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  print(spec)
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  TPM_mvf <- TPM_tab_avg[[(spec_tes)]] - TPM_tab_avg[[(spec_ova)]]

  TE_bias <- case_when(
    TPM_mvf > 1 ~ "Testes Bias",
    TPM_mvf < -1 ~ "Ovaries Bias",
    TRUE ~ "No Bias"
  )

  mvf_TPM_table <- data.table(TE = TPM_tab_avg$TE,
                              ova_TPM = TPM_tab_avg[[(spec_ova)]],
                              tes_TPM = TPM_tab_avg[[(spec_tes)]],
                              express_bias = TE_bias)

  g <- ggplot(mvf_TPM_table, aes(x = tes_TPM, y = ova_TPM, color = express_bias)) +
    geom_point(size = 1.5) +
    scale_color_manual(name = NULL, values = c("black", "red", "blue")) +
    geom_abline(slope = 1, intercept = 0) +
    geom_abline(slope = 1, intercept = -1, linetype = "dotted") +
    geom_abline(slope = 1, intercept = 1, linetype = "dotted") +
    xlab("Testes TE expression (log2 TPM)") + ylab("Ovaries TE expression (log2 TPM)") +
    xlim(-15, 16) + ylim(-15, 16) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(0.8, "cm"),
          legend.text = element_text(size = 18))
  plot_list[[i]] <- g
}

### Combine species panels (shared legend) and save ###
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_dir, "FigureS2_TE_expression_testes_vs_ovaries_dot.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 25, height = 5, units = "in")
