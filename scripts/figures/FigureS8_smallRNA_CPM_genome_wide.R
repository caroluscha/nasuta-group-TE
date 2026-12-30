# Figure S8: genome-wide small RNA abundance (log10 CPM, all reads, 20kb windows) in ovaries vs testes for each species,
# Muller elements only, with repeat density track and boxplots of high (> 0.3 repeat fraction) vs low repeat windows
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/CPM_genome_wide.R
# Run from scripts/figures/:  Rscript FigureS8_smallRNA_CPM_genome_wide.R
# Inputs:  small-rna-seq/processed/genome_coverage/20kb/<library>_mappedto<genome>_20kb_CPM.bed   (small-rna-seq/scripts/19_srnaseq_genome_window_CPM.sh)
#          reference/annotations/<genome>_20kb_repeatfrac.bed                                   (reference/scripts/setup/10_repeat_fraction_windows.sh)
#          reference/metadata/srnaseq_metadata.tsv
# Output:  plots/FigureS8_smallRNA_CPM_genome_wide.png
library(dplyr)
library(ggplot2)
library(data.table)
library(Rfast)
library(gridExtra)
library(grid)
library(cowplot)

### Directories (Relative paths from scripts/figures/) ###
metadata_dir <- "../../reference/metadata/"
saf_dir <- "../../reference/annotations/"
CPM_dir <- "../../small-rna-seq/processed/genome_coverage/20kb/"
out_plots_dir <- "../../plots/"
dir.create(out_plots_dir, showWarnings = F)

### File names ###
CPM_20kb_reps_files <- list.files(path = CPM_dir, pattern = "_20kb_CPM.bed") %>% grep(pattern = "dmel", invert = T, value = T)
sRNA_meta_file <- "srnaseq_metadata.tsv"
frac_repeat_files <- list.files(path = saf_dir, pattern = "_20kb_repeatfrac.bed" )

### Open files ###
sRNA_meta_table <- fread(file = paste0(metadata_dir, sRNA_meta_file))

### Define variables ###
chromosomes <- c("Muller_A", "Muller_B", "Muller_DC", "Muller_E", "Muller_F")
chromosomes_labels <- sub("_", " ", chromosomes)
species_full <- c("D. albomicans", "D. nasuta", "D. kepulauana", "D. s. sulfurigaster", "D. pallidifrons")
species <- c("alb", "nas", "kep", "sul", "pal" )
all_plots <- list()

for (i in seq_along(species_full)) {
  spec <- species[i]
  print(spec)
  ova_sRNA_meta <- sRNA_meta_table %>% filter(Species == spec, Tissue == "ova")
  tes_sRNA_meta <- sRNA_meta_table %>% filter(Species == spec, Tissue == "tes")

  frac_repeat_file <- grep(pattern = spec, x = frac_repeat_files, value = T)
  frac_repeat <- fread(file = paste0(saf_dir, frac_repeat_file)) %>% arrange(V1, V2)

  ova_reps <- data.table()
  tes_reps <- data.table()

  # log10 CPM per replicate (all windows, sorted by chr and start)
  for (j in seq_along(ova_sRNA_meta$Library)) {
    ova_rep_file <- grep(pattern = ova_sRNA_meta$Library[j], x = CPM_20kb_reps_files, value = T)
    ova_CPM_rep <- fread(file = paste0(CPM_dir, ova_rep_file)) %>% arrange(V1, V2)
    ova_reps[, (paste0(spec, "_ova_", ova_sRNA_meta$Replicate[j])) := log10(ova_CPM_rep[[4]])]
  }
  for (k in seq_along(tes_sRNA_meta$Library)) {
    tes_rep_file <- grep(pattern = tes_sRNA_meta$Library[k], x = CPM_20kb_reps_files, value = T)
    tes_CPM_rep <- fread(file = paste0(CPM_dir, tes_rep_file)) %>% arrange(V1, V2)
    tes_reps[, (paste0(spec, "_tes_", tes_sRNA_meta$Replicate[k])) := log10(tes_CPM_rep[[4]])]
  }

  ova_minmax <- as.matrix(ova_reps) %>% rowMinsMaxs() %>% transpose()
  tes_minmax <- as.matrix(tes_reps) %>% rowMinsMaxs() %>% transpose()

  ova_avg_CPM <- rowMeans(ova_reps)
  tes_avg_CPM <- rowMeans(tes_reps)

  pre_tab <- data.table("chr" = ova_CPM_rep$V1,
                        "chr_pos" = ova_CPM_rep$V2,
                        "position" = as.numeric(c(1:length(ova_CPM_rep[[ 1 ]] ) )),
                        "ova_avg_CPM" = ova_avg_CPM,
                        "tes_avg_CPM" = tes_avg_CPM,
                        "ova_min" = ova_minmax[,1],
                        "ova_max" = ova_minmax[,2],
                        "tes_min" = tes_minmax[,1],
                        "tes_max" = tes_minmax[,2],
                        "frac_rep" = frac_repeat$V7)

  # high vs low repeat windows (repeat fraction > 0.3)
  hi_rep_nwind <- nrow(frac_repeat[V7 > 0.3])
  lo_rep_nwind <- nrow(frac_repeat[V7 < 0.3])
  rep_wind <-  ifelse(frac_repeat$V7 > 0.3, paste0("High Repeat \n(", hi_rep_nwind, " Windows)"),
                      paste0("Low Repeat \n(", lo_rep_nwind, " Windows)"))

  pre_tab_ova <- data.table("chr" = ova_CPM_rep$V1,
                            "chr_pos" = ova_CPM_rep$V2,
                            "CPM" = ova_avg_CPM,
                            "frac_rep" = frac_repeat$V7,
                            "tis" = "ova",
                            "hi_lo_rep" = rep_wind)
  pre_tab_tes <- data.table("chr" = tes_CPM_rep$V1,
                            "chr_pos" = tes_CPM_rep$V2,
                            "CPM" = tes_avg_CPM,
                            "frac_rep" = frac_repeat$V7,
                            "tis" = "tes",
                            "hi_lo_rep" = rep_wind)
  rep_tab <- rbind(pre_tab_ova, pre_tab_tes)

  # genome-wide panel: Muller elements only
  tab <- pre_tab %>% filter(chr %in% chromosomes)
  chr_zero <- which(tab$chr_pos == 0)
  chr_lines <- c(0, chr_zero[-1], length(tab$chr))
  chr_ticks <- diff(chr_lines)/2 + chr_zero

  b <- ggplot(data = rep_tab, aes(x = tis, y = CPM, fill = tis)) +
    geom_boxplot(alpha = 0.75) +
    facet_grid(~hi_lo_rep) +
    scale_fill_manual(values = c("red", "blue")) +
    scale_x_discrete(labels = c("ova" = "ovaries", "tes" = "testes")) +
    ylab("sRNA CPM") +
    ylim(-6,6) +
    theme_classic() +
    theme(legend.position = "none",
          axis.title.x = element_blank(),
          axis.text = element_text(size = 15),
          axis.title.y = element_blank(),
          strip.text = element_text(size = 15))

  p <- ggplot(tab) +
    geom_ribbon(aes(x = position, ymin = tes_min, ymax = tes_max), color = "lightblue", alpha = 0.5) +
    geom_ribbon(aes(x = position, ymin = ova_min, ymax = ova_max), color = "pink", alpha = 0.5) +
    geom_point(aes(x = position, y = ova_avg_CPM, color = "ovaries"), size = 1.5) +
    geom_point(aes(x = position, y = tes_avg_CPM, color = "testes"), size = 1.5) +
    scale_colour_manual(values = c("red", "blue"),
                        name = NULL) +
    geom_tile(aes(x = position, y = -5.5, fill = frac_rep)) +
    scale_fill_gradientn(colours = c("white", "white", "darkgreen"), values = scales::rescale(c(0, 0.3, 1)),
                         guide = "colorbar") +
    scale_x_continuous(breaks = chr_ticks, labels = chromosomes_labels) +
    ggtitle(species_full[i]) +
    geom_vline(xintercept = chr_lines) +
    ylim(c(-6,6)) +
    ylab('log10(sRNA CPM)') +
    theme_classic() +
    theme(axis.title.x = element_blank(),
          axis.text =  element_text(size = 15),
          axis.title = element_text(size = 17),
          legend.position = "none",
          plot.title = element_text(hjust = 0, face = "italic", size = 35))

  combined_pb <- arrangeGrob(p, b, ncol = 2, widths = c(4, 1))
  all_plots[[i]] <- combined_pb
}

### Shared legend ###
legend_plot <- ggplot(tab) +
  geom_point(aes(x = position, y = ova_avg_CPM, color = "ovaries"), size = 2) +
  geom_point(aes(x = position, y = tes_avg_CPM, color = "testes"), size = 2) +
  geom_tile(aes(x = position, y = -5.5, fill = frac_rep)) +
  scale_colour_manual(values = c("red", "blue"), name = NULL) +
  scale_fill_gradient(low = "white", high = "darkgreen", name = "Repeat Density") +
  guides(
    color = guide_legend(override.aes = list(size = 8), direction = "vertical"),
    fill = guide_colorbar(barwidth = 14, barheight = 1, direction = "horizontal",title.position = "top")
  ) +
  theme(legend.key = element_blank(),
        legend.box = "horizontal",
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 17))
shared_legend <- get_legend(legend_plot)

final_plot <- arrangeGrob(
  do.call(grid.arrange, c(all_plots, ncol = 1)),  # stack vertically
  shared_legend,
  ncol = 1,
  heights = c(5, 0.25)
)

png(file = paste0(out_plots_dir,"FigureS8_smallRNA_CPM_genome_wide.png"), width = 1500, height = 2250)
grid.draw(final_plot)
dev.off()
