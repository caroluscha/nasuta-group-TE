# Figure 4B: testes vs ovaries weighted ping-pong z-scores
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/pingpong_dot.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

### Directories ###
TE_list_dir <- "../../reference/te_consensus/"
sRNA_metadata_dir <- "../../reference/metadata/"
tables_dir <- "../../reference/tables/"
out_dir <- "../../plots/"

### File names ###
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
sRNA_metadata_file <- "srnaseq_metadata.tsv"
zscore_file <- "TE_piRNA_pingpong_zscores_avg_v3_FILTERED.txt"
zscore_weighted_file <- "TE_piRNA_pingpong_zscores_weighted_avg_v3_FILTERED.txt"
CPM_file <- "TE_piRNA_CPM_avgs_miRNA_norm.txt"
out_dot <- "TE_pingpong_zscore_dot_test.pdf"
out_dot_w <- "TE_pingpong_weighted_zscore_dot_test.pdf"

### Open Files ###
sRNA_metadata <- fread(file.path(sRNA_metadata_dir, sRNA_metadata_file))
pingpong_zscore_tab <- fread(file.path(tables_dir, zscore_file))
pingpong_zscore_weighted_tab <- fread(file.path(tables_dir, zscore_weighted_file))
CPM_tab <- fread(file.path(tables_dir, CPM_file))
species <- c("alb", "nas", "kep", "sul", "pal")
zscore_dot_list <- list()
zscore_weighted_dot_list <- list()
i <- 1

for (i in seq_along(species)) {
  spec <- species[i]
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  zscore_tab <- data.table(TE = pingpong_zscore_tab$TE,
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

  ova_zscore_tab <- data.table(TE = pingpong_zscore_tab$TE,
                               zscore = pingpong_zscore_tab[[(spec_ova)]],
                               weight_zscore = pingpong_zscore_weighted_tab[[(spec_ova)]],
                               CPM = CPM_tab[[spec_ova]],
                               tissue = "ovaries")

  tes_zscore_tab <- data.table(TE = pingpong_zscore_tab$TE,
                               zscore = pingpong_zscore_tab[[(spec_tes)]],
                               weight_zscore = pingpong_zscore_weighted_tab[[(spec_tes)]],
                               CPM = CPM_tab[[spec_tes]],
                               tissue = "testes")
  combined_zscore_tab <- rbind(ova_zscore_tab, tes_zscore_tab)

  # Define color mapping
  target_colors <- c(
    "testes" = "blue",
    "ovaries" = "red",
    "both" = "#5E3C99",
    "none" = "gray60"
  )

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
          legend.key.size = unit(1, "cm"),       # <-- increase box size
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 20)
    ) +
    labs(x = "ovaries z-score", y = "testes z-score", color = "Targeted\ntissue")

  round_up <- function(x, base = 10) ceiling(max(x, na.rm = TRUE) / base) * base
  round_down <- function(x, base = 10) floor(min(x, na.rm = TRUE) / base) * base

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
  final_plot

  zscore_dot_list[[i]] <- final_plot

  ### weighted zscores
  weighted_tab <- data.table(
    TE = pingpong_zscore_tab$TE,
    ova_zscore = pingpong_zscore_weighted_tab[[spec_ova]],
    tes_zscore = pingpong_zscore_weighted_tab[[spec_tes]]
  )

  weighted_tab[is.na(weighted_tab)] <- 0

  weighted_tab[, target := fifelse(
    tes_zscore > ova_zscore + 30 & tes_zscore > 30, "testes",  # <-- estimated cutoff; adjust as needed
    fifelse(ova_zscore > tes_zscore + 30 & ova_zscore > 30, "ovaries",
            fifelse(abs(tes_zscore - ova_zscore) <= 30 & tes_zscore > 30 & ova_zscore > 30, "both", "none")
    ))]

  weighted_main_data <- weighted_tab[ova_zscore <= 300 & tes_zscore <= 300]  # <-- adjust cutoff range if needed
  weighted_inset_data <- weighted_tab[ova_zscore > 300 | tes_zscore > 300]

  weighted_colors <- c("testes" = "blue", "ovaries" = "red", "both" = "#5E3C99", "none" = "gray60")

  weighted_main_plot <- ggplot(weighted_main_data, aes(x = ova_zscore, y = tes_zscore, color = target)) +
    geom_point(size = 1.5) +
    scale_color_manual(values = weighted_colors) +
    guides(color = guide_legend(override.aes = list(size = 5))) +
    geom_abline(slope = 1, intercept = 0) +
    geom_abline(slope = 1, intercept = 30, linetype = "dashed") +  # <-- threshold line
    geom_abline(slope = 1, intercept = -30, linetype = "dashed") +
    coord_cartesian(xlim = c(0, 300), ylim = c(0, 400)) +  # <-- estimated range
    annotate("text", x = 0, y = 280, label = "TEs with Extreme weighted z-scores", size = 4.5, fontface = "italic", hjust = 0) +
    theme_classic() +
    theme(axis.title = element_text(size = 20),
          axis.text = element_text(size = 15),
          legend.position = "none",
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 20)
    ) +
    labs(x = "ovaries weighted z-score", y = "testes weighted z-score", color = "Targeted\ntissue")

  # Compute inset limits
  round_up <- function(x, base = 10) ceiling(max(x, na.rm = TRUE) / base) * base
  round_down <- function(x, base = 10) floor(min(x, na.rm = TRUE) / base) * base

  weighted_x_range <- range(weighted_inset_data$ova_zscore, na.rm = TRUE)
  weighted_y_range <- range(weighted_inset_data$tes_zscore, na.rm = TRUE)

  weighted_xlim <- c(round_down(weighted_x_range), round_up(weighted_x_range))
  weighted_ylim <- c(round_down(weighted_y_range), round_up(weighted_y_range))

  weighted_inset_plot <- ggplot(weighted_inset_data, aes(x = ova_zscore, y = tes_zscore, color = target)) +
    geom_point(size = 2, alpha = 0.9) +
    scale_color_manual(values = weighted_colors) +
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
  weighted_final_plot
  zscore_weighted_dot_list[[i]] <- weighted_final_plot

}

zscore_dot_final <- wrap_plots(plotlist = zscore_dot_list, nrow = 1, guides = "collect") &  # <-- ADDED: combine + share legend
  theme(legend.position = "right"
  )
zscore_dot_final

ggsave(paste0(out_dir, out_dot),
       plot = zscore_dot_final,
       width = 25, height = 5, units = "in", device = "pdf"
)

zscore_weighted_dot_final <- wrap_plots(plotlist = zscore_weighted_dot_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")
zscore_weighted_dot_final

ggsave(paste0(out_dir, out_dot_w),
      plot = zscore_weighted_dot_final,
      width = 25, height = 5, units = "in", device = "pdf")

