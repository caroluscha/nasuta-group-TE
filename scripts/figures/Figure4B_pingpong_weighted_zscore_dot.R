# Figure 4B: testes vs ovaries piRNA-weighted ping-pong z-scores, one panel per species
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/pingpong_dot.R
# Inputs:  reference/tables/TE_piRNA_pingpong_zscores_{avg,weighted_avg}_v3_FILTERED.txt  (small-rna-seq/scripts/16_srnaseq_pingpong_zscore_filter_avg_qc.R)
# Outputs: plots/Figure4B_pingpong_weighted_zscore_dot.pdf   (Figure 4B)
#          plots/pingpong_zscore_dot_unweighted.pdf            (same layout with unweighted z-scores; not in the dissertation)
# Weighted plot: "testes"/"ovaries" = one tissue > the other + 30 and > 30; "both" = both > 30 and within 30;
# dashed lines = diagonal +/- 30. TEs above 300 in either tissue are shown in the inset. Missing z-scores = 0.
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
out_dot <- "pingpong_zscore_dot_unweighted.pdf"
out_dot_w <- "Figure4B_pingpong_weighted_zscore_dot.pdf"

### Open Files ###
pingpong_zscore_tab <- fread(file.path(tables_dir, zscore_file))
pingpong_zscore_weighted_tab <- fread(file.path(tables_dir, zscore_weighted_file))
species <- c("alb", "nas", "kep", "sul", "pal")
zscore_dot_list <- list()
zscore_weighted_dot_list <- list()

# Point colors
target_colors <- c(
  "testes" = "blue",
  "ovaries" = "red",
  "both" = "#5E3C99",
  "none" = "gray60"
)

# Inset axis limits rounded to the nearest 10
round_up <- function(x, base = 10) ceiling(max(x, na.rm = TRUE) / base) * base
round_down <- function(x, base = 10) floor(min(x, na.rm = TRUE) / base) * base

for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  ### unweighted z-scores (cutoff 3; inset above 30) ###
  zscore_tab <- data.table(TE = pingpong_zscore_tab$feature,
                           ova_zscore = pingpong_zscore_tab[[(spec_ova)]],
                           tes_zscore = pingpong_zscore_tab[[(spec_tes)]],
                           ova_weight_zscore = pingpong_zscore_weighted_tab[[(spec_ova)]],
                           tes_weight_zscore = pingpong_zscore_weighted_tab[[(spec_tes)]]
                           )
  zscore_tab[is.na(zscore_tab)] <- 0
  zscore_tab[, target := fifelse(
    tes_zscore > ova_zscore + 3 & tes_zscore > 3, "testes",
    fifelse(ova_zscore > tes_zscore + 3 & ova_zscore > 3, "ovaries",
            fifelse(abs(tes_zscore - ova_zscore) <= 3 & tes_zscore > 3 & ova_zscore > 3, "both", "none")
    ))]

  main_data <- zscore_tab[ova_zscore <= 30 & tes_zscore <= 30]
  inset_data <- zscore_tab[ova_zscore > 30 | tes_zscore > 30]

  main_plot <- ggplot(main_data, aes(x = ova_zscore, y = tes_zscore, color = target)) +
    geom_point(size = 1.5) +
    guides(color = guide_legend(override.aes = list(size = 5)))  +
    scale_color_manual(values = target_colors) +
    geom_abline(slope = 1, intercept = 0) +
    geom_abline(slope = 1, intercept = 3, linetype = "dashed") +
    geom_abline(slope = 1, intercept = -3, linetype = "dashed") +
    coord_cartesian(xlim = c(0, 20), ylim = c(0, 40)) +
    annotate("text", x = 0, y = 28, label = "TEs with Extreme z-scores", size = 4.5, fontface = "italic", hjust = 0) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "none",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 20)
    ) +
    labs(x = "ovaries z-score", y = "testes z-score", color = "Targeted\ntissue")

  x_range <- range(inset_data$ova_zscore, na.rm = TRUE)
  y_range <- range(inset_data$tes_zscore, na.rm = TRUE)

  inset_xlim <- c(round_down(x_range), round_up(x_range))
  inset_ylim <- c(round_down(y_range), round_up(y_range))

  inset_plot <- ggplot(inset_data, aes(x = ova_zscore, y = tes_zscore, color = target)) +
    geom_point(size = 2, alpha = 0.9) +
    scale_color_manual(values = target_colors) +
    guides(color = "none") +
    coord_cartesian(xlim = inset_xlim, ylim = inset_ylim) +
    theme_classic(base_size = 8) +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      axis.text = element_text(size = 6),
      axis.title = element_blank(),
      axis.ticks = element_line(linewidth = 0.3)
    )

  final_plot <- main_plot +
    inset_element(inset_plot, left = 0.05, bottom = 0.7, right = 0.6, top = 0.98)
  zscore_dot_list[[i]] <- final_plot

  ### weighted z-scores (Figure 4B; cutoff 30; inset above 300) ###
  weighted_tab <- data.table(
    TE = pingpong_zscore_tab$feature,
    ova_zscore = pingpong_zscore_weighted_tab[[spec_ova]],
    tes_zscore = pingpong_zscore_weighted_tab[[spec_tes]]
  )

  weighted_tab[is.na(weighted_tab)] <- 0

  weighted_tab[, target := fifelse(
    tes_zscore > ova_zscore + 30 & tes_zscore > 30, "testes",
    fifelse(ova_zscore > tes_zscore + 30 & ova_zscore > 30, "ovaries",
            fifelse(abs(tes_zscore - ova_zscore) <= 30 & tes_zscore > 30 & ova_zscore > 30, "both", "none")
    ))]

  weighted_main_data <- weighted_tab[ova_zscore <= 300 & tes_zscore <= 300]
  weighted_inset_data <- weighted_tab[ova_zscore > 300 | tes_zscore > 300]

  weighted_main_plot <- ggplot(weighted_main_data, aes(x = ova_zscore, y = tes_zscore, color = target)) +
    geom_point(size = 1.5) +
    scale_color_manual(values = target_colors) +
    guides(color = guide_legend(override.aes = list(size = 5))) +
    geom_abline(slope = 1, intercept = 0) +
    geom_abline(slope = 1, intercept = 30, linetype = "dashed") +
    geom_abline(slope = 1, intercept = -30, linetype = "dashed") +
    coord_cartesian(xlim = c(0, 300), ylim = c(0, 400)) +
    annotate("text", x = 0, y = 280, label = "TEs with Extreme weighted z-scores", size = 4.5, fontface = "italic", hjust = 0) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "none",
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 20)
    ) +
    labs(x = "ovaries weighted z-score", y = "testes weighted z-score", color = "Targeted\ntissue")

  # Inset limits
  weighted_x_range <- range(weighted_inset_data$ova_zscore, na.rm = TRUE)
  weighted_y_range <- range(weighted_inset_data$tes_zscore, na.rm = TRUE)

  weighted_xlim <- c(round_down(weighted_x_range), round_up(weighted_x_range))
  weighted_ylim <- c(round_down(weighted_y_range), round_up(weighted_y_range))

  weighted_inset_plot <- ggplot(weighted_inset_data, aes(x = ova_zscore, y = tes_zscore, color = target)) +
    geom_point(size = 2, alpha = 0.9) +
    scale_color_manual(values = target_colors) +
    coord_cartesian(xlim = weighted_xlim, ylim = weighted_ylim) +
    guides(color = "none") +
    theme_classic(base_size = 8) +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      axis.text = element_text(size = 6),
      axis.title = element_blank(),
      axis.ticks = element_line(linewidth = 0.3)
    )

  weighted_final_plot <- weighted_main_plot +
    inset_element(weighted_inset_plot, left = 0.05, bottom = 0.7, right = 0.6, top = 0.98)
  zscore_weighted_dot_list[[i]] <- weighted_final_plot

}

### Combine species panels (shared legend) and save ###
zscore_dot_final <- wrap_plots(plotlist = zscore_dot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_dir, out_dot),
       plot = zscore_dot_final,
       width = 25, height = 5, units = "in", device = "pdf"
)

zscore_weighted_dot_final <- wrap_plots(plotlist = zscore_weighted_dot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(paste0(out_dir, out_dot_w),
       plot = zscore_weighted_dot_final,
       width = 25, height = 5, units = "in", device = "pdf")

