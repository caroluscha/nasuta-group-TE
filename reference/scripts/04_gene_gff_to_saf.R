# Convert gene annotations (GFF) to SAF format for featureCounts
# Run from reference/scripts/:  Rscript 04_gene_gff_to_saf.R
# Input:  ../annotations/<genome>_gene.gff
# Output: ../annotations/<genome>_gene.saf   (GeneID, Chr, Start, End, Strand)

library(dplyr)
library(data.table)

saf_dir <- "../annotations/"
gff_dir <- "../annotations/"

gff_files <- list.files(path = gff_dir, pattern = "_gene.gff")

for (i in seq_along(gff_files)) {
  gff_file <- gff_files[i]
  gff <- fread(file = file.path(gff_dir, gff_file))
  saf_out <- sub(x = gff_file, pattern = "gff", replacement = "saf")
  # gene ID from the attributes column (ID=...;)
  gene_names <- sub(x = gff$V9, pattern = ";.*", replacement = "") %>% sub(pattern = "ID=", replacement = "")
  saf <- data.table(GeneID = gene_names,
                    Chr = gff$V1,
                    Start = gff$V4,
                    End = gff$V5,
                    Strand = gff$V7)
  fwrite(file = paste0(saf_dir, saf_out), x = saf, sep = "\t", row.names = F, col.names = T, quote = F )
}
