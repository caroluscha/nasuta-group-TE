# Figure 3A insets: fraction of piRNA reads by feature (CHECK: confirm this made the pies)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/sRNA_counts_frac_pie.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)

### Directories ###
subcounts_dir <- "../../small-rna-seq/processed/subcounts/mapped/"
TE_list_dir <- "../../reference/te_consensus/"
sRNA_metadata_dir <- "../../reference/metadata/"
saf_dir <- "../../reference/annotations/"

### File names ###
files <- list.files(path = subcounts_dir ,pattern = "_gene_repeat_subcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
TE_list_file <- "nasuta_group_consesus_repeat.fasta.fai"
sRNA_metadata_file <- "srnaseq_metadata.tsv"
saf_genes_files <- list.files(path = saf_dir, pattern = "gene.saf")
saf_repeats_files <- list.files(path = saf_dir, pattern = ".fasta.out.saf")

### Open files and setup variables ###
TE_list_fai <- fread(paste0(TE_list_dir,TE_list_file))
TE_list <- TE_list_fai[[1]] %>% sub(pattern = "#.*", replacement = "")
mapped_reads_tab <- fread(paste0(sRNA_metadata_dir, sRNA_metadata_file))
species_tissue <- paste(mapped_reads_tab$V2, mapped_reads_tab$V3, sep = "_")
spec <- mapped_reads_tab$V2
tis <- mapped_reads_tab$V3

fract_table <- data.table()
fractmapped_table <- data.table()
top_counts_table <- data.table()

for (i in 1:length(files)) {

spec_tis <- species_tissue[i]
file <- paste0(subcounts_dir, files[i])

saf_repeats_file <-  grep(pattern = spec[i], x = saf_repeats_files, value = T)
saf_genes_file <- grep(pattern = spec[i], x = saf_genes_files, value = T)
repeat_list <- fread(paste0(saf_dir, saf_repeats_file))[[1]]
gene_list <- fread(paste0(saf_dir, saf_genes_file))[[1]]

counts_tab <- fread(file)
colnames(counts_tab) <- c("Geneid", "Chr", "Start", "End", "Strand", "Length", "Counts")
counts_tab <-  counts_tab %>% arrange(desc(rank(Counts)))
TE_counts_tab <- counts_tab %>% filter(Geneid %in% TE_list)
satellite_counts_tab <- counts_tab %>% filter(Geneid %in% repeat_list) %>%
  filter(!Geneid %in% TE_list)
gene_counts_tab <- counts_tab %>% filter(Geneid %in% gene_list)

mapped_reads <- mapped_reads_tab[[i,7]]

TE_counts_sum <- sum(TE_counts_tab[[7]])
satellite_counts_sum <- sum(satellite_counts_tab[[7]])
gene_counts_sum <- sum(gene_counts_tab[[7]])
assinged_counts_total <- TE_counts_sum + satellite_counts_sum + gene_counts_sum

feature_types <- c("TE", "satellite", "genes")
feature_types2 <- c("TE", "satellite", "genes", "unassigned")
counts_fract <- c(TE_counts_sum , satellite_counts_sum , gene_counts_sum ) / assinged_counts_total
unassigned <- mapped_reads - sum(TE_counts_sum , satellite_counts_sum , gene_counts_sum)
counts_fract_mapped <- c(TE_counts_sum , satellite_counts_sum , gene_counts_sum, unassigned) / mapped_reads

top_counts_table <- rbind(top_counts_table,
                          head(TE_counts_tab) %>% mutate(species = spec[i], tissue = tis[i]),
                          head(gene_counts_tab) %>% mutate(species = spec[i], tissue = tis[i]))

temp_table <- data.table(feature = feature_types,
                          fract_assigned = round(counts_fract, digits = 3),
                         species = spec[i],
                         tissue = tis[i],
                         spec_tis = paste0(spec[i], "_", tis[i]))

temp_table2 <- data.table(feature = feature_types2,
                         fract_mapped = round(counts_fract_mapped,digits = 3),
                         species = spec[i],
                         tissue = tis[i],
                         spec_tis = paste0(spec[i], "_", tis[i]))

fract_table <- rbind(fract_table,temp_table)

fractmapped_table <- rbind(fractmapped_table, temp_table2)

}

fract_bar <- ggplot(data = fract_table, aes(x = tissue, y = fract_assigned,
                                            fill = factor(feature, levels = c("satellite", "TE", "genes")),
                                            label = fract_assigned) ) +
  geom_col(position = "stack") +
  facet_grid(~species) +
  labs(fill = "Features") +
  ylab("Fraction of assigned reads") +
  geom_text(size = 3, position = position_stack(vjust = 0.5)) +
  theme_classic() +
  theme(axis.title.x = element_blank()) +
  scale_fill_brewer(palette = "BuPu")
fract_bar

fract_bar2 <- ggplot(data = fractmapped_table, aes(x = tissue, y = fract_mapped,
                                            fill = factor(feature, levels = c("satellite", "TE", "genes", "unassigned")),
                                            label = fract_mapped) ) +
  geom_col(position = "stack") +
  facet_grid(~species) +
  labs(fill = "Features") +
  ylab("Fraction of mapped reads") +
  geom_text(size = 3, position = position_stack(vjust = 0.5)) +
  theme_classic() +
  theme(axis.title.x = element_blank()) +
  scale_fill_brewer(palette = "BuPu")
fract_bar2

