# Figure 1D: TE expression (log2 TPM) in ovaries and testes for Y-enriched vs non-Y-enriched TEs, per species
# Run from scripts/figures/:  Rscript Figure1D_TE_expression_Y_enriched_boxplot.R
# Inputs:  reference/tables/nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt  (rna-seq/scripts/05_rnaseq_calc_TE_TPM.R)
#          reference/tables/nasuta_group_TE_yenrich.txt                                      (wgs/scripts/09_wgs_get_y_linked_TEs.R)

library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

### Directories (Relative paths from scripts/figures/) ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
TPM_table_file <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum.txt"
yenrich_file <- "nasuta_group_TE_yenrich.txt"

### Open files ###
TPM_tab_avg <- fread(paste0(tables_dir, TPM_table_file))
yenrich <- fread(paste0(tables_dir, yenrich_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  # Y-enriched TEs (male - female log2 coverage > 1) from 09_wgs_get_y_linked_TEs.R
  Y_TEs <- yenrich[get(spec) == "Y-linked TEs", TE]

  # Expression data (TPM)
  tpm_spec <- TPM_tab_avg %>%
    select(TE, all_of(c(spec_ova, spec_tes)))

  # Calculate unique TE counts for the x-axis labels
  n_Y <- sum(tpm_spec$TE %in% Y_TEs)
  n_nonY <- sum(!(tpm_spec$TE %in% Y_TEs))

  # Create the label strings
  label_Y <- paste0("Y-Enriched\n(n = ", n_Y, ")")
  label_nonY <- paste0("Non-Y-Enriched\n(n = ", n_nonY, ")")

  # Convert to long format for ggplot
  tpm_long <- melt(setDT(tpm_spec),
                   id.vars = "TE",
                   measure.vars = c(spec_ova, spec_tes),
                   variable.name = "Sample",
                   value.name = "Expression")

  # Add categorical columns for plotting
  tpm_long[, Tissue := ifelse(Sample == spec_ova, "Ovaries", "Testes")]
  tpm_long[, Y_Enriched := ifelse(TE %in% Y_TEs, label_Y, label_nonY)]

  # Convert to factors so they plot in a specific order
  tpm_long$Tissue <- factor(tpm_long$Tissue, levels = c("Ovaries", "Testes"))
  tpm_long$Y_Enriched <- factor(tpm_long$Y_Enriched, levels = c(label_nonY, label_Y))

  box_plot <- ggplot(tpm_long, aes(x = Y_Enriched, y = Expression, fill = Tissue)) +
    geom_boxplot(alpha = 0.8, outlier.size = 1.5, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("Ovaries" = "red", "Testes" = "blue")) +
    labs(x = NULL,
         y = "log2(TPM)",
         fill = "Tissue") +
    ylim(-14, 16) +
    theme_classic() +
    theme(axis.title = element_text(size = 16),
          axis.text = element_text(size = 14),
          plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
          legend.text = element_text(size = 14),
          legend.title = element_text(size = 16))

  plot_list[[i]] <- box_plot
}

# combine panels and share the legend
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right",
        legend.spacing.y = unit(1, "cm"))

print(final_plot)

ggsave(paste0(out_dir, "Figure1D_TE_expression_Y_enriched_boxplot.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 25, height = 6, units = "in")
