# Table 1: number of Y-enriched and sex-biased TE families per species (of 318 TE families)
# Testis/ovary-biased: DESeq2 padj < 0.05 and |log2 fold change| > 1
# Y-enriched: log2 male:female genomic coverage > 1
# Run from scripts/tables/:  Rscript Table1_Y_enriched_sex_biased_TE_counts.R
# Inputs:  reference/tables/<spec>_diff_express_all_star.txt           (rna-seq/scripts/05_rnaseq_diff_express.R)
#          reference/tables/nasuta_group_TE_yenrich.txt               (wgs/scripts/08_wgs_get_y_linked_TEs.R)
#          reference/te_consensus/nasuta_group_consesus_repeat_list.txt (reference/scripts/setup/04_make_TE_list.R)
# Output:  tables/Table1_Y_enriched_sex_biased_TE_counts.txt

library(data.table)

### Directories (Relative paths from scripts/tables/) ###
tables_dir <- "../../reference/tables/"
TE_list_dir <- "../../reference/te_consensus/"
out_dir <- "../../reference/tables/"
dir.create(out_dir, showWarnings = F)

### File names ###
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
yenrich_file <- "nasuta_group_TE_yenrich.txt"
out_name <- "Table1_Y_enriched_sex_biased_TE_counts.txt"

### Open files ###
TE_list <- fread(paste0(TE_list_dir, TE_list_file))[[1]]
yenrich <- fread(paste0(tables_dir, yenrich_file))

### Define variables ###
species <- c("alb", "nas", "kep", "sul", "pal")
species_names <- c("D. albomicans", "D. nasuta", "D. kepulauana", "D. s. sulfurigaster", "D. pallidifrons")

table1 <- data.table()
for (i in seq_along(species)) {
  spec <- species[i]
  diff_express_tab <- fread(paste0(tables_dir, spec, "_diff_express_all_star.txt"))
  TE_diff_express_tab <- diff_express_tab[Geneid %in% TE_list & !is.na(padj)]

  Y_TE_list <- yenrich[get(spec) == "Y-linked TEs", TE]
  mbias_TE <- TE_diff_express_tab[padj < 0.05 & log2FoldChange > 1, Geneid]
  fbias_TE <- TE_diff_express_tab[padj < 0.05 & log2FoldChange < -1, Geneid]

  table1 <- rbind(table1, data.table(species = species_names[i],
                                     Y_enriched = length(Y_TE_list),
                                     testis_biased = length(mbias_TE),
                                     ovary_biased = length(fbias_TE),
                                     Y_enriched_testis_biased = length(intersect(Y_TE_list, mbias_TE))))
}

print(table1)
fwrite(table1, file = paste0(out_dir, out_name), sep = "\t", quote = F)
