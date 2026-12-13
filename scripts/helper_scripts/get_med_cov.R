library(dplyr)
library(data.table)
library(zoo)
library(optparse)
library(tools)

parser <- OptionParser(usage = "takes a list of bed graph files with the 4th row being the average
                       coverage of the window and calculates the median of the average coverage")
#arguments for command line
parser <- add_option(parser, "--files", dest = "files", action = "store", type = "character",
                     help = "coverage files need to be in bedgraph format. Enter files as comma separated.
                     EX: --files FILE1,FILE2,FILE3")
parser <- add_option(parser, "--chr", dest = "chr", action = "store", type = "character", default = "",
                     help = "list of chromosomes/scaffolds to calculate the median of. usually provide autosomes
                     EX: --chr CHR1,CHR2,CHR3")
parser <- add_option(parser, "--xchr", dest = "xchr", action = "store", type = "character", default = "",
                     help = "list of X chromosomes/scaffolds to calculate the median of.
                     EX: --xchr CHR4,CHR5,CHR6")
parser <- add_option(parser, "--out", dest = "output", action = "store", type = "character", default = "",
                     help = "name of output file")

args <- parse_args(parser)

            

#assign argument inputs to variables 
files <- unlist(strsplit(args$files, ","))
chr <- unlist(strsplit(args$chr, ","))
xchr <- unlist(strsplit(args$xchr, ","))
output <- args$output

med_df <- data.table()

for (i in 1:length(files)) {
fle <- files[i]
avg_cov <- fread(file = fle, header=F)

#default: use all windows for autosomes and none for X (X median = NA)
avg_cov_auto <- avg_cov
avg_cov_X <- avg_cov[0,]

#coverage files will be filtered for specified chromosomes if provided
if (chr[1] != "") {
  avg_cov_auto <- avg_cov[ V1 %in% chr,] 
  avg_cov_X <- avg_cov[ V1 %in% xchr,]
  print("filtered")
} 

med <- median(as.double(avg_cov_auto$V4))
xmed <- median(as.double(avg_cov_X$V4))

print(fle)
print(chr)
print(paste("median coverage for autosomes:", med))
print(xchr)
print(paste("median coverage for X:", xmed))

file_name <- basename(fle)
med_df <- rbind(med_df, data.table(file = file_name, 
                                   median_cov = med, 
                                   X_median_cov = xmed))

}

write.table(med_df, file = output, row.names = F, quote = F, sep = "\t")
print("Done")
