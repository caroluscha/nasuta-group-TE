# Figure S9: sequence logos of the first 15 nt of piRNA-sized (23-30 nt) reads, per species (columns)
# and tissue/replicate (rows: ovaries rep1, rep2, testes rep1, rep2)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/piRNA_seqlogo.R
# Inputs:  small-rna-seq/processed/piRNA_read_sequences/*_readseq_sub500k_15bp.txt   (small-rna-seq/scripts/17_srnaseq_piRNA_read_sequences.sh)
#          reference/metadata/srnaseq_metadata.tsv
# Output:  plots/FigureS9_piRNA_sequence_logos.pdf
library(data.table)
library(dplyr)
library(ggplot2)
library(ggseqlogo)
library(patchwork)

### Directories ###
seq_dir <- "../../small-rna-seq/processed/piRNA_read_sequences/"
metadata_dir <- "../../reference/metadata/"
out_dir <- "../../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
seq_files <- list.files(path = seq_dir, pattern = "_readseq_sub500k_15bp.txt")
metadata_file <- "srnaseq_metadata.tsv"
out_file <- "FigureS9_piRNA_sequence_logos.pdf"

### Open files ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))

### Define variables ###
tissues <- c("ova",  "tes")
replicates <- c("rep1", "rep2")
species <- c("alb", "nas", "kep", "sul", "pal")
rows <- expand.grid(tissue = tissues, rep = replicates, stringsAsFactors = FALSE)
rows <- rows %>% arrange(tissue, rep)
plot_list <- list()

for (j in 1:nrow(rows)) {
  row_plots <- list()
  tis <- rows$tissue[j]
  rep <- rows$rep[j]
  for (i in seq_along(species)) {
    spec <- species[i]
    lib <- metadata_tab[Species == spec & Tissue == tis & Replicate == rep, Library]
    seq_file <- grep(lib, seq_files, value = T)
    seqs <- readLines(file.path(seq_dir, seq_file))
    seqlogo <- ggseqlogo(seqs, method = "prob", seq_type = "dna") +
      annotate("text", x = 1, y = 1.05, label = "1U", color = "red", size = 10, vjust = 0) +
      coord_cartesian(ylim = c(0, 1.1)) +
      xlab("Position (bp)") +
      scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
      theme_classic()
    row_plots[[i]] <- seqlogo
  }
  plot_list[[j]] <- wrap_plots(row_plots, nrow = 1)
}

full_plot <- wrap_plots(plot_list, ncol = 1)

ggsave(file.path(out_dir, out_file), full_plot, width = 25, height = 20, device = "pdf")
