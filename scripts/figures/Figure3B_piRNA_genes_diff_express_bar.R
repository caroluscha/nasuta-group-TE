# Figure 3B: log2 fold change (testes vs ovaries) of piRNA pathway genes for each species,
# colored by significant differential expression (padj <= 0.05)
# Run from scripts/figures/:  Rscript Figure3B_piRNA_genes_diff_express_bar.R
# Inputs:  reference/tables/<spec>_diff_express_all_star.txt  (rna-seq/scripts/05_rnaseq_diff_express.R)
#          reference/annotations/piRNA_genes_list.txt         (piRNA pathway gene IDs)

library(dplyr)
library(data.table)
library(forcats)
library(ggplot2)
library(grid)
library(patchwork)

###directories (Relative paths from scripts/figures/)
piRNA_gene_list_dir <- "../../reference/annotations/"
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

###file names
piRNA_gene_list_file <- "piRNA_genes_list.txt"
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>%
  grep(pattern = "sRNA", invert = T, value = T )

piRNA_gene_list <- fread(file = paste0(piRNA_gene_list_dir, piRNA_gene_list_file), header = F)
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  diff_express_file <- grep(pattern = spec, x = diff_express_files, value = T)

  diff_express_all <- fread(file = paste0(tables_dir, diff_express_file ), header = T)

  diff_express_pirna <- diff_express_all %>% filter(Geneid %in% piRNA_gene_list$V1) %>%
    arrange(rank(log2FoldChange))

  diff_express <- case_when(
    is.na(diff_express_pirna$padj) ~ "No significant\ndifferential expression",
    diff_express_pirna$padj > 0.05 ~ "No significant\ndifferential expression",
    diff_express_pirna$padj <= 0.05 & diff_express_pirna$log2FoldChange > 0 ~ "Significantly more\nexpressed in testes",
    diff_express_pirna$padj <= 0.05 & diff_express_pirna$log2FoldChange < 0 ~ "Significantly more\nexpressed in ovaries",
    TRUE ~ "No significant\ndifferential expression"
  )
  diff_express_pirna <- diff_express_pirna %>% mutate(diff_cat = diff_express)

  p <- ggplot(diff_express_pirna, aes(x = log2FoldChange, y = fct_reorder(Geneid, log2FoldChange, .desc = T), fill = diff_cat)) +
    geom_col() +
    coord_cartesian(xlim = c(-6,6)) +
    scale_fill_manual(values = c("No significant\ndifferential expression" = "grey",
                                 "Significantly more\nexpressed in ovaries" = "red",
                                 "Significantly more\nexpressed in testes" = "blue"),
                      name = NULL) +
    theme_classic() +
    theme(axis.title.x  = element_text(size = 20),
          axis.title.y  = element_blank(),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1.2, "cm"),
          legend.text = element_text(size = 15))

  plot_list[[i]] <- p
}

# y axis label on the first panel only, then combine panels and share the legend
plot_list[[1]] <- plot_list[[1]] + ylab("piRNA genes") + theme(axis.title.y = element_text(size = 20, angle = 90))
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_dir, "Figure3B_piRNA_genes_diff_express_bar.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 27, height = 9, units = "in")
