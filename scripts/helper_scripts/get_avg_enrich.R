# Average replicate enrichment files (column 4) into one enrichment file
# Usage: Rscript get_avg_enrich.R --enrich ENRICH1,ENRICH2,ENRICH3 --out OUT_avg.enrich
library(optparse)
library(data.table)
library(tools)

print(paste0("Using ", as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")), " cores"))
setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))

parser <- OptionParser(
  usage = 
    "Takes enrichment files produces an average enrichment file from the specified files")

parser <- add_option(parser, "--enrich", dest = "enrich_files", action = "store", type = "character", 
                     help = "Counts need to be in bedgraph format. Enter files as comma seperated. 
                     EX: --enrich FILE1,FILE2,FILE3")

parser <- add_option(parser, "--out", dest = "out", action = "store", type = "character", default = "",
                     help = "Can specify output name for average enrichment file. Will only take 1 argument 
                     EX: --out OUTPUT")
#parse arguments
args <- parse_args(parser)

#assign arguments to variables
enrich_files <- unlist(strsplit(args$enrich_files, ","))
output <- args$out

if (output == "") {
  output <- paste0(enrich_files[1], "_avg.enrich")
  } 

#Get coordinates of enrich file
print(paste0("Reading coordinates from: ", enrich_files[1]))
coords <- fread(enrich_files[1], select = 1:3, header = FALSE, showProgress = TRUE)

enrich_list <- vector("list", length(enrich_files))
#iterates over enrichment files and makes a table with all the enrichment values
for (i in seq_along(enrich_files)) {
  
  enrich_file <- enrich_files[i]
  print(paste0("Opening column 4 from file: ", enrich_file))
  enrich_list[[i]] <- fread(enrich_file, select = 4, header = FALSE, col.names = paste0("enr", i), showProgress = TRUE)
  
}

print("Combining columns and calculating averages...")
enrich_all <- as.data.table(do.call(cbind, enrich_list))
enrich_avg <- Reduce(`+`, enrich_all) / ncol(enrich_all)

avg_enr_out <- cbind(coords, enrich_avg)

print(paste0("Writing output to: ", output))
fwrite(avg_enr_out, file = output, row.names = F, col.names = F, quote = F, sep = "\t")
print("Done!")
