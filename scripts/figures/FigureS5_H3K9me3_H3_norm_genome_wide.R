# Figure S5: genome-wide H3K9me3 enrichment normalized by H3 (instead of input; 20kb windows) in ovaries vs testes,
# with repeat density track and boxplots of high vs low/moderate repeat windows (Wilcoxon test). Same layout as Figure 2A/B.
# Organized from: raw/nasuta_group_TE_chip/scripts/make_plot/chip_genome_wide.R (H3K9me3 / H3 settings)
# Run from scripts/figures/:  Rscript FigureS5_H3K9me3_H3_norm_genome_wide.R
# Inputs:  chip-seq/processed/enrich/20kb/*_20kb_H3_norm.enrich      (chip-seq/scripts/07_chipseq_calc_enrichment.sh, section 3)
#          reference/annotations/<genome>_20kb_repeatfrac.bed          (reference/scripts/setup/10_repeat_fraction_windows.sh)
#          reference/metadata/chipseq_metadata.tsv
# Output:  plots/FigureS5_H3K9me3_H3_norm_genome_wide.png
# alb testes H3K9me3 rep1 (DBCC051A01) and rep3 (DBCC051A07) are left out: their paired H3 ChIPs failed.

library(dplyr)
library(ggplot2)
library(data.table)
library(Rfast)
library(gridExtra)
library(grid)
library(cowplot)
library(ggsignif)

###directories (Relative paths from scripts/figures/)
metadata_dir <- "../../reference/metadata/"
saf_dir <- "../../reference/annotations/"
enrich_dir <- "../../chip-seq/processed/enrich/20kb/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

###file names
enrich_20kb_reps_files <- list.files(path = enrich_dir, pattern = "_20kb_H3_norm.enrich") %>% grep(pattern = "dmel", invert = T, value = T)
chip_meta_file <- "chipseq_metadata.tsv"
frac_repeat_files <- list.files(path = saf_dir, pattern = "_20kb_repeatfrac.bed" )

###open files
# H3K9me3 ChIPs from ovaries and testes (carcass samples left out)
chip_meta_table <- fread(file = paste0(metadata_dir, chip_meta_file)) %>% filter(mark == "H3K9me3") %>%
  filter(!tis %in% c("fcar", "mcar")) %>%
  filter(!Chip_ID %in% c("DBCC051A07", "DBCC051A01"))   # alb testes H3K9me3 whose H3 didn't work

###define tables, lists, and variables
chromosomes <- c("Muller_A", "Muller_B", "Muller_DC", "Muller_E", "Muller_F")
chrom_order <- c(chromosomes, "Unplaced_Scaffolds")
chromosomes_labels <- sub("_", " ", chrom_order) %>% sub(pattern = "Unplaced Scaffolds", replacement = "Unplaced\nScaffolds") %>%
  sub(pattern = "Muller F", replacement = "")
species_full <- c("D. albomicans", "D. nasuta", "D. kepulauana", "D. s. sulfurigaster", "D. pallidifrons")
species <- c("alb", "nas", "kep", "sul", "pal" )
all_plots <- list()

for (i in seq_along(species_full)) {
  spec <- species[i]
  print(spec)
  ova_chip_meta <- chip_meta_table %>% filter(spec == species[i], tis == "ova")
  tes_chip_meta <- chip_meta_table %>% filter(spec == species[i], tis == "tes")

  frac_repeat_file <- grep(pattern = spec, x = frac_repeat_files, value = T)
  frac_repeat <- fread(file = paste0(saf_dir, frac_repeat_file)) %>% arrange(V1, V2)

  ova_reps <- data.table()
  tes_reps <- data.table()

  for (j in seq_along(ova_chip_meta$Chip_ID)) {
    ova_rep_file <- grep(pattern = ova_chip_meta$Chip_ID[j], x = enrich_20kb_reps_files, value = T)

    ova_enrich_rep <- fread(file = paste0(enrich_dir,ova_rep_file)) %>% arrange(V1, V2)

    ova_rep_colname <- ova_chip_meta$rep_name[j]

    ova_reps[,(ova_rep_colname) := ova_enrich_rep[[4]]]

  }

  for (k in seq_along(tes_chip_meta$Chip_ID)) {
    tes_rep_file <- grep(pattern = tes_chip_meta$Chip_ID[k], x = enrich_20kb_reps_files, value = T)

    tes_enrich_rep <- fread(file = paste0(enrich_dir,tes_rep_file)) %>% arrange(V1, V2)

    tes_rep_colname <- tes_chip_meta$rep_name[k]

    tes_reps[,(tes_rep_colname) := tes_enrich_rep[[4]]]
  }

  ova_minmax <- as.matrix(ova_reps) %>% rowMinsMaxs() %>% transpose()
  tes_minmax <- as.matrix(tes_reps) %>% rowMinsMaxs() %>% transpose()

  ova_avg_enrich <- rowMeans(ova_reps)
  tes_avg_enrich <- rowMeans(tes_reps)

  pre_tab <- data.table("chr" = ova_enrich_rep$V1,
                    "chr_pos" = ova_enrich_rep$V2,
                    "ova_avg_enrich" = ova_avg_enrich,
                    "tes_avg_enrich" = tes_avg_enrich,
                    "ova_min" = ova_minmax[,1],
                    "ova_max" = ova_minmax[,2],
                    "tes_min" = tes_minmax[,1],
                    "tes_max" = tes_minmax[,2],
                    "frac_rep" = frac_repeat$V7)
  pre_tab[, chrom_class := fifelse(chr %in% chromosomes, chr, "Unplaced_Scaffolds")]
  pre_tab[, chrom_class := factor(chrom_class, levels = chrom_order)]
  setorder(pre_tab, chrom_class, chr_pos)
  pre_tab[, position := as.numeric(c(1:length(ova_enrich_rep[[ 1 ]] ) ))]

  hi_rep_nwind <- nrow(frac_repeat[V7 >= 0.5])
  lo_rep_nwind <- nrow(frac_repeat[V7 < 0.5])
  rep_wind <-  ifelse(frac_repeat$V7 >= 0.5, paste0("High Repeat \n(", hi_rep_nwind, " Windows)"),
                      paste0("Low/Moderate Repeat \n(", lo_rep_nwind, " Windows)"))

  pre_tab_ova <- data.table("chr" = ova_enrich_rep$V1,
                            "chr_pos" = ova_enrich_rep$V2,
                            "enrich" = ova_avg_enrich,
                            "frac_rep" = frac_repeat$V7,
                            "tis" = "ova",
                            "hi_lo_rep" = rep_wind)

  pre_tab_tes <- data.table("chr" = tes_enrich_rep$V1,
                            "chr_pos" = tes_enrich_rep$V2,
                            "enrich" = tes_avg_enrich,
                            "frac_rep" = frac_repeat$V7,
                            "tis" = "tes",
                            "hi_lo_rep" = rep_wind)

  rep_tab <- rbind(pre_tab_ova, pre_tab_tes)

  test_results <- rep_tab %>%
    group_by(hi_lo_rep) %>%
    summarize(
      pval = wilcox.test(enrich ~ tis)$p.value,
      .groups = "drop"
    ) %>%
    mutate(
      annotation = case_when(
        pval < 0.0001 ~ "****",
        pval < 0.001  ~ "***",
        pval < 0.01   ~ "**",
        pval < 0.05   ~ "*",
        TRUE          ~ "ns"
      ),
      group1 = "ova",
      group2 = "tes",
      y_pos = -5  # adjust to control vertical bar position
    )

  tab <- pre_tab

  chr_start_idx <- tab[, .I[1], by = chrom_class]$V1
  chr_lines <- c(0, chr_start_idx[-1], nrow(tab))

  chr_ticks <- diff(chr_lines) / 2 + chr_lines[-length(chr_lines)]

  b <- ggplot(data = rep_tab, aes(x = tis, y = enrich, fill = tis)) +
    geom_boxplot(alpha = 0.75) +
    facet_grid(~hi_lo_rep) +
    scale_fill_manual(values = c("red", "blue")) +
    scale_x_discrete(labels = c("ova" = "ovaries", "tes" = "testes")) +
    ylab("H3K9me3 enrichment") +
    coord_cartesian(ylim = c(-6, 6)) +
    geom_signif(
      data = test_results,
      aes(xmin = group1, xmax= group2,
          annotations = annotation
          ),
      y_position = -5,
      inherit.aes = FALSE,
      tip_length = 0,
      textsize = 6,
      manual = TRUE
    ) +
    theme_classic() +
    theme(legend.position = "none",
          axis.title.x = element_blank(),
          axis.text = element_text(size = 15),
          axis.title.y = element_blank(),
          strip.text = element_text(size = 15))

  p <- ggplot(tab) +
    geom_ribbon(aes(x = position, ymin = tes_min, ymax = tes_max), color = "lightblue", alpha = 0.5) +
    geom_ribbon(aes(x = position, ymin = ova_min, ymax = ova_max), color = "pink", alpha = 0.5) +
    geom_point(aes(x = position, y = ova_avg_enrich, color = "ovaries"), size = .7) +
    geom_point(aes(x = position, y = tes_avg_enrich, color = "testes"), size = .7) +
    scale_colour_manual(values = c("red", "blue"),
                        name = NULL) +
    geom_tile(aes(x = position, y = -5.5, fill = frac_rep)) +
    scale_fill_gradient(low = "white", high = "darkgreen", guide = "colorbar" ) +
    scale_x_continuous(breaks = chr_ticks, labels = chromosomes_labels) +
    ggtitle(species_full[i]) +
    geom_vline(xintercept = chr_lines) +
    coord_cartesian(ylim = c(-6, 6)) +
    ylab('log2(ChIP enrichment)') +
    theme_classic() +
    theme(axis.title.x = element_blank(),
          axis.text =  element_text(size = 18),
          axis.title = element_text(size = 18),
          legend.position = "none",
          plot.title = element_text(hjust = 0, face = "italic", size = 40)
    )
  combined_pb <- arrangeGrob(p, b, ncol = 2, widths = c(5, 2))
  all_plots[[i]] <- combined_pb
}

legend_plot <- ggplot(tab) +
  geom_point(aes(x = position, y = ova_avg_enrich, color = "ovaries"), size = 2) +
  geom_point(aes(x = position, y = tes_avg_enrich, color = "testes"), size = 2) +
  geom_tile(aes(x = position, y = -5.5, fill = frac_rep)) +
  scale_colour_manual(values = c("red", "blue"), name = NULL) +
  scale_fill_gradient(low = "white", high = "darkgreen", name = "Repeat Density") +
  guides(
    color = guide_legend(override.aes = list(size = 8), direction = "vertical"),
    fill = guide_colorbar(barwidth = 14, barheight = 1, direction = "horizontal",title.position = "top")
  ) +
  theme(legend.key = element_blank(),
        legend.box = "horizontal",
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18)
  )
shared_legend <- get_legend(legend_plot)

final_plot <- arrangeGrob(
  do.call(grid.arrange, c(all_plots, ncol = 1)),  # stack vertically
  shared_legend,
  ncol = 1,
  heights = c(5, 0.25)  # adjust as needed
)

out_file <- "FigureS5_H3K9me3_H3_norm_genome_wide.png"

png(file = paste0(out_plots_dir,out_file), width = 17, height = 25, res = 300, units = "in")
grid.draw(final_plot)
dev.off()
