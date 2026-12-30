# Figure 4C: ping-pong z-score violins, ovaries vs testes, one panel per species
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/pingpong_violin.R
# Inputs:  reference/tables/TE_piRNA_pingpong_zscores_{avg,weighted_avg}_v3_FILTERED.txt  (small-rna-seq/scripts/16_srnaseq_pingpong_zscore_filter_avg_qc.R)
# Outputs: plots/Figure4C_pingpong_zscore_violin.pdf            (Figure 4C)
#          plots/pingpong_zscore_violin_weighted.pdf   (same layout with weighted z-scores; not in the dissertation)
# n = number of TEs with a z-score (not NA) in each tissue. The y-axis is cut at 50 (coord_cartesian), so violins
# are computed from all TEs; the number of TEs above 50 is printed on each panel. Dashed line = z of 3.
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
zscore_file <- "TE_piRNA_pingpong_zscores_avg_v3_FILTERED.txt"
zscore_weighted_file <- "TE_piRNA_pingpong_zscores_weighted_avg_v3_FILTERED.txt"
out_violin <- "Figure4C_pingpong_zscore_violin.pdf"
out_violin_weight <- "pingpong_zscore_violin_weighted.pdf"

### Open Files ###
pingpong_zscore_tab <- fread(file.path(tables_dir, zscore_file))
pingpong_zscore_weighted_tab <- fread(file.path(tables_dir, zscore_weighted_file))
species <- c("alb", "nas", "kep", "sul", "pal")
zscore_violin_list <- list()
weight_zscore_violin_list <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  ova_zscore_tab <- data.table(TE = pingpong_zscore_tab$feature,
                               zscore = pingpong_zscore_tab[[(spec_ova)]],
                               weight_zscore = pingpong_zscore_weighted_tab[[(spec_ova)]],
                               tissue = "ovaries")

  tes_zscore_tab <- data.table(TE = pingpong_zscore_tab$feature,
                               zscore = pingpong_zscore_tab[[(spec_tes)]],
                               weight_zscore = pingpong_zscore_weighted_tab[[(spec_tes)]],
                               tissue = "testes")
  combined_zscore_tab <- rbind(ova_zscore_tab, tes_zscore_tab)

  ### For raw zscore ###
  n_by_tissue <- combined_zscore_tab[!is.na(zscore), .N, by = tissue]
  n_by_tissue[, label := paste0("n = ", N)]
  n_by_tissue[, y := -3]

  # Count TEs with z > 50 in testes
  extreme_count <- combined_zscore_tab[
    tissue == "testes" & !is.na(zscore),
    sum(zscore > 50)
  ]

  # Only create the annotation if at least 1 TE has z > 50
  if (extreme_count > 0) {
    extreme_zscore_testes <- data.table(
      tissue = "testes",
      label = paste0("z > 50:\nn = ", extreme_count),
      x = 2.05,
      y = 50
    )
  } else {
    extreme_zscore_testes <- data.table(x = numeric(0), y = numeric(0), label = character(0))  # Empty label
  }

  extreme_count_ovaries <- combined_zscore_tab[
    tissue == "ovaries" & !is.na(zscore),
    sum(zscore > 50)
  ]
  if (extreme_count_ovaries > 0) {
    extreme_zscore_ovaries <- data.table(
      tissue = "ovaries",
      label = paste0("z > 50:\nn = ", extreme_count_ovaries),
      x = 1.05,   # place just left of the "ovaries" violin (category x≈1)
      y = 50
    )
  } else {
    extreme_zscore_ovaries <- data.table(x = numeric(0), y = numeric(0), label = character(0))
  }
  extreme_zscore_both <- rbind(extreme_zscore_testes, extreme_zscore_ovaries, fill = TRUE)

  ### For weighted zscores ###
  n_by_tissue_weight <- combined_zscore_tab[!is.na(weight_zscore), .N, by = tissue]
  n_by_tissue_weight[, label := paste0("n = ", N)]
  n_by_tissue_weight[, y := -30]

  # Count TEs with weighted z > 500 in testes
  extreme_count_weight <- combined_zscore_tab[
    tissue == "testes" & !is.na(weight_zscore),
    sum(weight_zscore > 500)
  ]

  # Only create the annotation if at least 1 TE has weighted z > 500
  if (extreme_count_weight > 0) {
    extreme_zscore_testes_weight <- data.table(
      tissue = "testes",
      label = paste0("weighted\nz > 500:\nn = ", extreme_count_weight),
      x = 2.05,
      y = 500
    )
  } else {
    extreme_zscore_testes_weight <- data.table(x = numeric(0), y = numeric(0), label = character(0))  # Empty label
  }

  extreme_count_weight_ovaries <- combined_zscore_tab[
    tissue == "ovaries" & !is.na(weight_zscore),
    sum(weight_zscore > 500)
  ]
  if (extreme_count_weight_ovaries > 0) {
    extreme_zscore_ovaries_weight <- data.table(
      tissue = "ovaries",
      label = paste0("weighted\nz > 500:\nn = ", extreme_count_weight_ovaries),
      x = 1.05,   # place just left of the "ovaries" violin (category x≈1)
      y = 500
    )
  } else {
    extreme_zscore_ovaries_weight <- data.table(x = numeric(0), y = numeric(0), label = character(0))
  }
  extreme_zscore_weight_both <- rbind(extreme_zscore_testes_weight, extreme_zscore_ovaries_weight, fill = TRUE)

  ### Plots ###
  ### raw zscore ###
  zscore_violin <- ggplot(data = combined_zscore_tab, aes(x = tissue, y = zscore, fill = tissue)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.05, outlier.shape = NA, fill = NA)+
    scale_fill_manual(values = c("red","blue"), name = NULL) +
    geom_hline(yintercept = 3, linetype = "dashed", color = "gray30") +
    geom_text(data = n_by_tissue, aes(x = tissue, y = y, label = label), inherit.aes = FALSE, size = 5) +
    geom_text(
      data = extreme_zscore_both,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      size = 5,
      fontface = "italic",
      hjust = 0,
      vjust = 1
    ) +
    scale_y_continuous(
      breaks = c( 0, 3, 10, 20, 30, 40, 50)  # include 3 as a tick
    ) +
    coord_cartesian(ylim = c(-3, 50)) +
    ylab("ping-pong z-score") +

    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 20))
  zscore_violin_list[[i]] <- zscore_violin

  ### CPM weighted zscore ###
  weighted_zscore_violin <- ggplot(data = combined_zscore_tab, aes(x = tissue, y = weight_zscore, fill = tissue)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.05, outlier.shape = NA, fill = NA)+
    scale_fill_manual(values = c("red","blue"), name = NULL) +
    geom_hline(yintercept = 30, linetype = "dashed", color = "gray30") +
    geom_text(data = n_by_tissue_weight, aes(x = tissue, y = y, label = label), inherit.aes = FALSE, size = 5) +
    geom_text(
      data = extreme_zscore_weight_both,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      size = 5,
      fontface = "italic",
      hjust = 0,
      vjust = 1
    ) +
    scale_y_continuous(
      breaks = c( 0, 30, 100, 200, 300, 400, 500)  # include 30 as a tick
    ) +
    ylab("ping-pong weighted z-score") +
    coord_cartesian(ylim = c(-20, 500)) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text.x = element_blank(),
          axis.title.x = element_blank(),
          axis.text = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 20))
  weight_zscore_violin_list[[i]] <- weighted_zscore_violin

}

### Combine species panels (shared legend) and save ###
zscore_violin_final <- wrap_plots(plotlist = zscore_violin_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_dir, out_violin),
       plot = zscore_violin_final,
       width = 25, height = 5, units = "in", device = "pdf"
)

weight_zscore_violin_final <- wrap_plots(plotlist = weight_zscore_violin_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_dir, out_violin_weight),
       plot = weight_zscore_violin_final,
       width = 25, height = 5, units = "in", device = "pdf"
)

