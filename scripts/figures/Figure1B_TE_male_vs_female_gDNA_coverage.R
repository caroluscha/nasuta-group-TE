# Figure 1B: log2 male vs female TE coverage (gDNA) for each species, Y-linked TEs highlighted
# Run from scripts/figures/:  Rscript Figure1B_TE_male_vs_female_gDNA_coverage.R
# Inputs:  reference/tables/nasuta_group_TE_gcov.txt     (07_wgs_make_TE_cov_table.R)
#          reference/tables/nasuta_group_TE_yenrich.txt  (08_wgs_get_y_linked_TEs.R)

library(data.table)
library(ggplot2)
library(patchwork)
library(Cairo)

### Directories (Relative paths from scripts/figures/) ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
gdna_cov_file <- "nasuta_group_TE_gcov.txt"
yenrich_file <- "nasuta_group_TE_yenrich.txt"

### Define Variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
plot_list <- list()

### Open files ###
gdna_cov <- fread(paste0(tables_dir, gdna_cov_file))
yenrich <- fread(paste0(tables_dir, yenrich_file))
stopifnot(identical(gdna_cov[[1]], yenrich[[1]]))   # same TEs in the same order

for (i in seq_along(species)) {
  spec <- species[i]
  print(spec)
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  TE_list <- gdna_cov[[1]]

  ova_gcov <- gdna_cov[[(spec_ova)]]
  tes_gcov <- gdna_cov[[(spec_tes)]]

  # Y-linked call from 08_wgs_get_y_linked_TEs.R
  y_linked_TE <- as.factor(yenrich[[(spec)]])

  gcov <- data.table(TE = TE_list,
                     ova = ova_gcov,
                     tes = tes_gcov,
                     Y_TE =y_linked_TE)

  g <- ggplot(gcov, aes(x = tes, y = ova, color = Y_TE)) +
    geom_point(size = 2) +
    scale_color_manual(name = NULL, values = c("Autosome/X TEs" = "black", "Y-linked TEs" = "orange")) +
    geom_abline(slope = 1, intercept = 0) +
    geom_abline(slope = 1, intercept = -1, linetype = "dotted") +
    geom_abline(slope = 1, intercept = 1, linetype = "dotted") +
    xlab("log2 Male TE Coverage") + ylab("log2 Female TE Coverage") +
    xlim(-2, 13) + ylim(-2, 13) +
    guides(colour = guide_legend(override.aes = list(size = 5))) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(0.8, "cm"),
          legend.text = element_text(size = 18))

  plot_list[[i]] <- g
}

# combine panels and share the legend
final_plot <- wrap_plots(plotlist = plot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

print(final_plot)

ggsave(paste0(out_dir, "Figure1B_TE_male_vs_female_gDNA_coverage.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 25, height = 5, units = "in")
