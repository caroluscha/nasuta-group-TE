# Figure 1C: volcano plots of TE differential expression (testes vs ovaries) for each species
# Ovaries/testes bias TEs: padj <= 0.05 and |log2 fold change| >= 1; Y-linked TEs highlighted
# Run from scripts/figures/:  Rscript Figure1C_TE_diff_express_volcano.R
# Inputs:  reference/tables/<spec>_diff_express_all_star.txt           (rna-seq/scripts/05_rnaseq_diff_express.R)
#          reference/tables/nasuta_group_TE_yenrich.txt               (wgs/scripts/08_wgs_get_y_linked_TEs.R)
#          reference/te_consensus/nasuta_group_consesus_repeat_list.txt (reference/scripts/setup/04_make_TE_list.R)

library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

### Directories (Relative paths from scripts/figures/) ###
tables_dir <- "../../reference/tables/"
TE_list_dir <- "../../reference/te_consensus/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>%
  grep(pattern = "sRNA", invert = T, value = T)
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
yenrich_file <- "nasuta_group_TE_yenrich.txt"

### Check for the TE list ###
if (!file.exists(paste0(TE_list_dir, TE_list_file))) {
  stop("Missing TE list. Make it first with: Rscript ../../reference/scripts/setup/04_make_TE_list.R")
}

### Open files ###
TE_list_tab <- fread(paste0(TE_list_dir, TE_list_file))
yenrich <- fread(paste0(tables_dir, yenrich_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
TE_list <- TE_list_tab[[1]]
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]

  diff_express_file <- grep(x = diff_express_files, pattern = spec, value = T)
  diff_express_tab <- fread(paste0(tables_dir, diff_express_file))

  TE_diff_express_tab <- diff_express_tab[Geneid %in% TE_list]

  # cap values so all points fit on the plot
  TE_diff_express_tab[,padj_capped := pmin(-log10(padj), 50)]
  TE_diff_express_tab[,log2FoldChange_capped := pmax(pmin(log2FoldChange, 15), -10)]

  # Y-linked TEs from 08_wgs_get_y_linked_TEs.R
  Y_TE_list <- yenrich[get(spec) == "Y-linked TEs", TE]
  Y_TE <- TE_diff_express_tab[Geneid %in% Y_TE_list]

  mbias_TE <- subset(TE_diff_express_tab, padj <= 0.05) %>% subset( log2FoldChange >= 1)

  fbias_TE <- subset(TE_diff_express_tab, padj <= 0.05) %>% subset( log2FoldChange <= -1)

  diff <- ggplot(TE_diff_express_tab, aes(x = log2FoldChange_capped, y = padj_capped)) +
    geom_point(colour = "grey", alpha = 0.75, size = 2) +
    geom_point(data=mbias_TE, aes(colour = "Testes bias TEs"), size = 2 ) +
    geom_point(data=fbias_TE, aes(colour = "Ovaries bias TEs"), size = 2 ) +
    geom_point(data=Y_TE, aes(colour = "Y-linked TEs"), size = 2) +
    scale_colour_manual(values = c("Ovaries bias TEs" = "red", "Testes bias TEs" = "blue", "Y-linked TEs" = "orange"),
                        name = NULL) +
    geom_vline(xintercept = c(-1,1), linetype = "longdash") +
    geom_hline(yintercept = -log10(0.05), linetype = "longdash") +
    coord_cartesian(xlim=c(-10, 15), ylim=c(0, 50)) +
    ylab("-log10(p-value)") + xlab("log2 Fold Change") +
    guides(colour = guide_legend(override.aes = list(size = 5))) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(0.8, "cm"),
          legend.text = element_text(size = 18, margin = margin(t = 4)))

  plot_list[[i]] <- diff
}

# combine panels and share the legend
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right",
        legend.spacing.y = unit(1, "cm"))

print(final_plot)

ggsave(paste0(out_dir, "Figure1C_TE_diff_express_volcano.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 25, height = 7, units = "in")
