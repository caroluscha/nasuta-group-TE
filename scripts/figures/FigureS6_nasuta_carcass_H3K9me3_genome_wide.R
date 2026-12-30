# Figure S6: genome-wide H3K9me3 enrichment (over input, 20kb windows) in D. nasuta female vs male carcass,
# with repeat density track and boxplots of high vs low/moderate repeat windows (Wilcoxon test)
# Organized from: raw/nasuta_group_TE_chip/scripts/make_plot/chip_genome_wide_carcass.R
# Run from scripts/figures/:  Rscript FigureS6_nasuta_carcass_H3K9me3_genome_wide.R
# Inputs:  chip-seq/processed/enrich/20kb/DBCC049F5_mappedtodnasuta_00_20kb.enrich   (female carcass H3K9me3; chip-seq/scripts/07)
#          chip-seq/processed/enrich/20kb/DBCC049F7_mappedtodnasuta_00_20kb.enrich   (male carcass H3K9me3)
#          reference/annotations/dnasuta_00_20kb_repeatfrac.bed                      (reference/scripts/setup/10_repeat_fraction_windows.sh)
# Output:  plots/FigureS6_nasuta_carcass_H3K9me3_genome_wide.png
# High repeat = repeat fraction >= 0.5, as in Figure 2B.
library(dplyr)
library(ggplot2)
library(data.table)
library(gridExtra)
library(grid)
library(cowplot)
library(ggsignif)

### Directories (Relative paths from scripts/figures/) ###
enrich_dir <- "../../chip-seq/processed/enrich/20kb/"
saf_dir <- "../../reference/annotations/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

### File names ###
fcar_file <- "DBCC049F5_mappedtodnasuta_00_20kb.enrich"
mcar_file <- "DBCC049F7_mappedtodnasuta_00_20kb.enrich"
frac_repeat_file <- "dnasuta_00_20kb_repeatfrac.bed"

### Open files ###
fcar_enrich <- fread(file.path(enrich_dir, fcar_file)) %>% arrange(V1, V2)
mcar_enrich <- fread(file.path(enrich_dir, mcar_file)) %>% arrange(V1, V2)
frac_repeat <- fread(file = file.path(saf_dir, frac_repeat_file)) %>% arrange(V1, V2)

### Define variables ###
chromosomes <- c("Muller_A", "Muller_B", "Muller_DC", "Muller_E", "Muller_F")
chrom_order <- c(chromosomes, "Unplaced_Scaffolds")
chromosomes_labels <- sub("_", " ", chrom_order) %>% sub(pattern = "Unplaced Scaffolds", replacement = "Unplaced\nScaffolds") %>%
  sub(pattern = "Muller F", replacement = "")

### Genome-wide table, ordered by Muller element then position ###
pre_tab <- data.table("chr" = fcar_enrich$V1,
                      "chr_pos" = fcar_enrich$V2,
                      "fcar_enrich" = fcar_enrich$V4,
                      "mcar_enrich" = mcar_enrich$V4,
                      "frac_rep" = frac_repeat$V7)
pre_tab[, chrom_class := fifelse(chr %in% chromosomes, chr, "Unplaced_Scaffolds")]
pre_tab[, chrom_class := factor(chrom_class, levels = chrom_order)]
setorder(pre_tab, chrom_class, chr_pos)
pre_tab[, position := seq(nrow(pre_tab))]

### High vs low/moderate repeat windows ###
hi_rep_nwind <- nrow(frac_repeat[V7 >= 0.5])
lo_rep_nwind <- nrow(frac_repeat[V7 < 0.5])
rep_wind <-  ifelse(frac_repeat$V7 >= 0.5, paste0("High Repeat \n(", hi_rep_nwind, " Windows)"),
                    paste0("Low/Moderate Repeat \n(", lo_rep_nwind, " Windows)"))

# Boxplot table built from the enrichment files in chr / position order, the same order as frac_repeat,
# so each window keeps its own repeat label (as in Figure 2B). The original script took enrichment from the
# re-sorted pre_tab, which shuffled the high/low labels among the unplaced-scaffold windows.
fcar_pre_tab <- data.table("chr" = fcar_enrich$V1,
                           "chr_pos" = fcar_enrich$V2,
                           "enrich" = fcar_enrich$V4,
                           "frac_rep" = frac_repeat$V7,
                           "tis" = "fcar",
                           "hi_lo_rep" = rep_wind)
mcar_pre_tab <- data.table("chr" = mcar_enrich$V1,
                           "chr_pos" = mcar_enrich$V2,
                           "enrich" = mcar_enrich$V4,
                           "frac_rep" = frac_repeat$V7,
                           "tis" = "mcar",
                           "hi_lo_rep" = rep_wind)
rep_tab <- rbind(fcar_pre_tab, mcar_pre_tab)

tab <- pre_tab
chr_start_idx <- tab[, .I[1], by = chrom_class]$V1
chr_lines <- c(0, chr_start_idx[-1], nrow(tab))
chr_ticks <- diff(chr_lines) / 2 + chr_lines[-length(chr_lines)]

### Wilcoxon test, female vs male carcass, within each repeat group ###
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
    group1 = "fcar",
    group2 = "mcar"
  )

### Boxplots ###
b <- ggplot(data = rep_tab, aes(x = tis, y = enrich, fill = tis)) +
  geom_boxplot(alpha = 0.75) +
  facet_grid(~hi_lo_rep) +
  scale_fill_manual(values = c("red", "blue")) +
  scale_x_discrete(labels = c("fcar" = "female\ncarcass", "mcar" = "male\ncarcass")) +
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

### Genome-wide dot plot ###
p <- ggplot(tab) +
  geom_point(aes(x = position, y = fcar_enrich, color = "fcar"), size = .7) +
  geom_point(aes(x = position, y = mcar_enrich, color = "mcar"), size = .7) +
  scale_colour_manual(values = c("red", "blue"),
                      name = NULL) +
  geom_tile(aes(x = position, y = -5.5, fill = frac_rep)) +
  scale_fill_gradient(low = "white", high = "darkgreen", guide = "colorbar" ) +
  scale_x_continuous(breaks = chr_ticks, labels = chromosomes_labels) +
  geom_vline(xintercept = chr_lines) +
  ylim(c(-6,6)) +
  ylab('log2(ChIP enrichment)') +
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.text =  element_text(size = 18),
        axis.title = element_text(size = 18),
        legend.position = "none")

combined_pb <- arrangeGrob(p, b, ncol = 2, widths = c(5, 3))

### Shared legend ###
legend_plot <- ggplot(tab) +
  geom_point(aes(x = position, y = fcar_enrich, color = "fcar"), size = 2) +
  geom_point(aes(x = position, y = mcar_enrich, color = "mcar"), size = 2) +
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
        legend.title = element_text(size = 18))
shared_legend <- get_legend(legend_plot)

final_plot <- arrangeGrob(
  combined_pb,
  shared_legend,
  ncol = 1,
  heights = c(5, 0.6)
)
png(file = paste0(out_plots_dir,"FigureS6_nasuta_carcass_H3K9me3_genome_wide.png"), width = 17, height = 8, res = 300, units = "in")
grid.draw(final_plot)
dev.off()
