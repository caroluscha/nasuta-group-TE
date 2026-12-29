# Gene SAF (for featureCounts) and gene BED from the gene-only GFF
# SAF: GeneID (from ID=), Chr, Start, End, Strand  (from gff2saf.R)
# BED: chr, start - 1, end, GeneID, 0, strand      (from saf2bed.R)
# Run from reference/scripts/setup/:  Rscript 06_make_gene_saf_bed.R
# Input:   ../../annotations/<genome>_gene.gff   (05_make_gene_gff_gtf.sh)
# Outputs: ../../annotations/<genome>_gene.saf
#          ../../annotations/<genome>_gene.bed

library(dplyr)
library(data.table)

### Directories (Relative paths from reference/scripts/setup/) ###
anno_dir <- "../../annotations/"

### Define variables ###
genomes <- c("dalbomicans_03", "dnasuta_00", "dkepuluana_03", "dsulfurigaster_01", "dpallidifrons_PN175")

for (i in seq_along(genomes)) {
  genome <- genomes[i]
  gff <- fread(file = paste0(anno_dir, genome, "_gene.gff"), header = F, sep = "\t", quote = "")

  gene_names <- sub(x = gff$V9, pattern = ";.*", replacement = "") %>% sub(pattern = "ID=", replacement = "")
  saf <- data.table(GeneID = gene_names,
                    Chr = gff$V1,
                    Start = gff$V4,
                    End = gff$V5,
                    Strand = gff$V7)
  bed <- data.table(chr = saf$Chr,
                    start = saf$Start - 1,
                    end = saf$End,
                    gene = saf$GeneID,
                    score = 0,
                    strand = saf$Strand)

  fwrite(saf, file = paste0(anno_dir, genome, "_gene.saf"), sep = "\t", row.names = F, col.names = T, quote = F)
  fwrite(bed, file = paste0(anno_dir, genome, "_gene.bed"), sep = "\t", row.names = F, col.names = F, quote = F)
  message(genome, ": ", nrow(saf), " genes")
}
