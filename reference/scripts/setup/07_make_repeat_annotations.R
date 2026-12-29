# Repeat, TE-only and other-repeat annotations from each genome's RepeatMasker GFF
# TE only       = repeats whose name is in the TE consensus list
# Other repeats = all other RepeatMasker hits (simple repeats, low complexity, rRNA, ...)
# (from repmaskgff2bed.R, gff2saf.R, make_other_repeats_saf.R and saf2bed.R)
# Run from reference/scripts/setup/:  Rscript 07_make_repeat_annotations.R
# Inputs:  ../../annotations/<genome>.RM/<genome>.fasta.out.gff            (RepeatMasker, 01_repeatmask_genomes.sh)
#          ../../te_consensus/nasuta_group_consesus_repeat_list.txt       (04_make_TE_list.R)
# Outputs in ../../annotations/:
#          <genome>.fasta.out.gff                       repeat GFF (copy of the RepeatMasker GFF)
#          <genome>.RM/<genome>.fasta.out.bed           repeat BED: chr, start, end, name (start as in the GFF)
#          <genome>.fasta.out.saf                       repeat SAF: GeneID = repeat name
#          <genome>.fasta.out_TE_only.gff / .saf / .bed
#          <genome>.fasta.out_other_repeats_noTE.saf / .bed
#          BEDs from SAFs: chr, start - 1, end, name, 0, strand

library(dplyr)
library(data.table)

### Directories (Relative paths from reference/scripts/setup/) ###
anno_dir <- "../../annotations/"
TE_list_dir <- "../../te_consensus/"

### File names ###
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"

if (!file.exists(paste0(TE_list_dir, TE_list_file))) {
  stop("Missing TE list. Make it first with: Rscript 04_make_TE_list.R")
}

### Open files ###
TE_list <- fread(paste0(TE_list_dir, TE_list_file), header = F)[[1]]

### Define variables ###
genomes <- c("dalbomicans_03", "dnasuta_00", "dkepuluana_03", "dsulfurigaster_01", "dpallidifrons_PN175")

saf2bed <- function(saf) {
  data.table(chr = saf$Chr, start = saf$Start - 1, end = saf$End,
             name = saf$GeneID, score = 0, strand = saf$Strand)
}

for (i in seq_along(genomes)) {
  genome <- genomes[i]
  rm_gff_file <- paste0(anno_dir, genome, ".RM/", genome, ".fasta.out.gff")
  out_base <- paste0(anno_dir, genome, ".fasta.out")

  ### RepeatMasker GFF (skip the ## header lines)
  rm_gff <- fread(rm_gff_file, header = F, sep = "\t", quote = "", skip = "RepeatMasker")
  rep_name <- sub('^.*Motif:([^"]*)".*$', "\\1", rm_gff$V9)
  is_TE <- rep_name %in% TE_list

  ### Repeat GFF, BED and SAF (all RepeatMasker hits)
  file.copy(rm_gff_file, paste0(out_base, ".gff"), overwrite = T)
  rep_bed <- data.table(chr = rm_gff$V1, start = rm_gff$V4, end = rm_gff$V5, rep_name = rep_name)
  rep_saf <- data.table(GeneID = rep_name, Chr = rm_gff$V1, Start = rm_gff$V4, End = rm_gff$V5, Strand = rm_gff$V7)

  fwrite(rep_bed, paste0(anno_dir, genome, ".RM/", genome, ".fasta.out.bed"), sep = "\t", col.names = F, quote = F)
  fwrite(rep_saf, paste0(out_base, ".saf"), sep = "\t", col.names = T, quote = F)

  ### TE-only GFF, SAF and BED
  fwrite(rm_gff[is_TE], paste0(out_base, "_TE_only.gff"), sep = "\t", col.names = F, quote = F)
  fwrite(rep_saf[is_TE], paste0(out_base, "_TE_only.saf"), sep = "\t", col.names = T, quote = F)
  fwrite(saf2bed(rep_saf[is_TE]), paste0(out_base, "_TE_only.bed"), sep = "\t", col.names = F, quote = F)

  ### Other (non-TE) repeats SAF and BED
  fwrite(rep_saf[!is_TE], paste0(out_base, "_other_repeats_noTE.saf"), sep = "\t", col.names = T, quote = F)
  fwrite(saf2bed(rep_saf[!is_TE]), paste0(out_base, "_other_repeats_noTE.bed"), sep = "\t", col.names = F, quote = F)

  message(genome, ": ", nrow(rep_saf), " repeats, ", sum(is_TE), " TE, ", sum(!is_TE), " other repeats")
}
