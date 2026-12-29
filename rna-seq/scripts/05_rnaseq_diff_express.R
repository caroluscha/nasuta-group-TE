# Differential expression between testes and ovaries for each species (DESeq2, design = ~species_tissue)
# Run twice per species: gene + repeat counts, and gene + intergenic counts
# log2FoldChange > 0 = higher in testes (tes vs ova)
# Run from rna-seq/scripts/:  Rscript 05_rnaseq_diff_express.R
# Inputs:  ../processed/featcounts/*_gene_featcounts_star.txt, *_repeat_featcounts_star.txt,
#          *_intergenic_featcounts_star.txt                       (03_rnaseq_feature_counts.sh)
#          ../../reference/metadata/rnaseq_metadata.tsv
# Outputs in ../../reference/tables/:
#          <spec>_diff_express_all_star.txt               genes + repeats
#          <spec>_diff_express_gene_intergenic_star.txt   genes + intergenic regions

library(DESeq2)
library(dplyr)
library(data.table)

###directories (Relative paths from rna-seq/scripts/)
tables_dir <- "../../reference/tables/"
metadata_dir <- "../../reference/metadata/"
featcounts_dir <- "../processed/featcounts/"

###file names
gene_featcounts_files <- list.files(path = featcounts_dir, pattern = "gene_featcounts_star.txt") %>%
  grep(pattern = "summary", invert = T, value = T)

RNA_meta_file <- "rnaseq_metadata.tsv"

# second set of counts added to the gene counts, and the output file ending for each
count_types <- c("_repeat" = "_diff_express_all_star.txt",
                 "_intergenic" = "_diff_express_gene_intergenic_star.txt")

###open files
meta_tab <- fread(file = paste0(metadata_dir, RNA_meta_file))
meta_all <- data.frame(sample = meta_tab$Sample_ID,
                       genome = meta_tab$Genome,
                       species_tissue = paste0(meta_tab$spec, "_", meta_tab$tis),
                       replicate = paste0(meta_tab$spec, "_", meta_tab$tis, "_", meta_tab$Replicate),
                       species = meta_tab$spec,
                       stringsAsFactors = T)

###define tables, lists, and variables
species_all <- c("alb","kep", "nas", "pal", "sul")
species_full <- c("D. albomicans", "D. kepuluana", "D. nasuta", "D. pallidifrons", "D.s. sulfurigaster")

for (count_type in names(count_types)) {
for (i in seq_along(species_all)){
#species for this loop
  spec <- species_all[i]
  print(paste(spec, count_type))
#getting all files from species
  spe_files <- grep(x = gene_featcounts_files, pattern = spec, value = T)
  spe_file1 <- spe_files[1]
  repeat_spe_file1 <- sub(x = spe_file1, pattern = "_gene", replacement = count_type)

  gene_counts1 <- read.table(file = paste0(featcounts_dir, spe_file1), header = T) %>%
    subset(select = Geneid)
  repeat_counts1 <- read.table(file = paste0(featcounts_dir, repeat_spe_file1), header = T) %>%
    subset(select = Geneid)

  spe_meta <- meta_all %>% filter(species == spec) %>% arrange(species_tissue)
  counts_tab <- rbind(gene_counts1, repeat_counts1)

  for (j in seq_along(spe_meta$sample)) {

    gene_sample <- grep(pattern = spe_meta$sample[j], x = gene_featcounts_files, value = T)
    repeat_sample <- sub(x = gene_sample, pattern = "_gene", replacement = count_type)
    gene_counts_temp <- read.table(paste0(featcounts_dir, gene_sample), header = T)
    repeat_counts_temp <- read.table(paste0(featcounts_dir, repeat_sample), header = T)
    counts_temp <- rbind(gene_counts_temp, repeat_counts_temp)
    col_name <- colnames(gene_counts_temp)[7] %>%
      sub(pattern = "_mappedto.*",replacement = "") %>%
      sub(pattern = ".*mapped.", replacement = "")

    # column 7 = counts (fractional multi-mapping counts are truncated to integers)
    counts_tab[,1+j] <- as.integer(counts_temp[,7])
    colnames(counts_tab)[1+j] <- col_name

  }
  counts_mat <- counts_tab
  rownames(counts_mat) <- counts_tab$Geneid

  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                              colData = spe_meta,
                              design = ~species_tissue,
                              tidy = T)

  des <- DESeq(dds)
  res <- results(des)
  res_dataframe <- data.frame("Geneid" = rownames(res),res)

  outfile <- paste0(spec, count_types[[count_type]])

  fwrite(res_dataframe, file = paste0(tables_dir,outfile), row.names = F, col.names = T, quote = F)
}
}
