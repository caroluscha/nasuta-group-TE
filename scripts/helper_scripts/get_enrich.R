# Calculate ChIP enrichment per window: log2((ChIP / ChIP median coverage + 0.01) / (input / input median coverage + 0.01))
# Usage: Rscript get_enrich.R --chip CHIP_COUNTS.bed --input INPUT_COUNTS.bed --medcov MEDCOV.txt --enr_out OUT.enrich
library(optparse)
library(data.table)
library(tools)

print(paste0("Using ", as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")), " cores"))
setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))

parser <- OptionParser(
  usage = 
    "Takes in chip and input counts to generate enrichment files.
  Need to provide chip, input, median coverage for chip and input,
  and chromosomes if filtering for chromosomes")

parser <- add_option(parser, "--chip", dest = "chip_file", action = "store", type = "character", 
                     help = "Counts need to be in bedgraph format. 
                     EX: --chip FILE1")
parser <- add_option(parser, "--input", dest = "input_file", action = "store", type = "character",
                     help = "Counts need to be in bedgraph format.  
                     EX: --input FILE1")
parser <- add_option(parser,"--medcov", dest = "medcov_file", action = "store", type = "character",
                     help = "median coverage file. use get_medcov.R to get this file")
parser <- add_option(parser, "--enr_out", dest = "enr_out", action = "store", type = "character", default = "",
                     help = "Can specify basenames for enrichment files that are output. 
                      Basenames must be equal to number of chip/input files. Enter as comma seperated.
                      EX: --enr_out BASE1")

#parse arguments
args <- parse_args(parser)

#assign arguments to variables
chip_file <- args$chip_file
input_file <- args$input_file
medcov_file <- args$medcov_file
enr_out <- args$enr_out

###variable set for testing script

#series of checks to make sure arguments are inputed correctly with error messages
if (is.null(chip_file) || length(chip_file) == 0 ||
    is.null(input_file) || length(input_file) == 0) {
  stop("Please provide at least one ChIP-seq file and one input control file.")
}

#reading medcov file into a data table
medcov_tab <- fread(medcov_file, header = TRUE, stringsAsFactors = FALSE)
medcov_tab[, sample_id := sub("_mappedto.*", "", basename(file))]

#extracts sample id from chip and input counts file names
chip_id  <- sub("_mappedto.*", "", basename(chip_file))
input_id <- sub("_mappedto.*", "", basename(input_file))

#matches sample ids with table and gets the med_cov value 
chip_hits  <- medcov_tab[sample_id == chip_id,  median_cov]
input_hits <- medcov_tab[sample_id == input_id, median_cov]

if (length(chip_hits) == 0) {
  stop(sprintf("Median coverage for ChIP sample_id '%s' not found in %s", chip_id, medcov_file))
}
if (length(chip_hits) > 1) {
  stop(sprintf("Duplicate median coverage rows for ChIP sample_id '%s' in %s", chip_id, medcov_file))
}
if (length(input_hits) == 0) {
  stop(sprintf("Median coverage for input sample_id '%s' not found in %s", input_id, medcov_file))
}
if (length(input_hits) > 1) {
  stop(sprintf("Duplicate median coverage rows for input sample_id '%s' in %s", input_id, medcov_file))
}

medcov_chip  <- as.double(chip_hits)
medcov_input <- as.double(input_hits)

if (is.na(medcov_chip) || !is.finite(medcov_chip)) {
  stop(sprintf("Median coverage value is NA/Inf for ChIP sample_id '%s' in %s", chip_id, medcov_file))
}
if (is.na(medcov_input) || !is.finite(medcov_input)) {
  stop(sprintf("Median coverage value is NA/Inf for input sample_id '%s' in %s", input_id, medcov_file))
}

print(paste("Median coverage for", chip_file, "is", medcov_chip))
print(paste("Median coverage for", input_file, "is", medcov_input))

#reading chip and input files into datatable
print("reading files")
bed_chip <- fread(chip_file, header = FALSE, stringsAsFactors = FALSE, showProgress = T)
bed_input <- fread(input_file, header = FALSE, stringsAsFactors = FALSE, showProgress = T)

if (length(bed_chip[[1]]) != length(bed_input[[1]])) {
  stop("Number of rows for ChIP and input files do not match")
}

same_coords <- all(bed_chip[[1]] == bed_input[[1]] &
                     bed_chip[[2]] == bed_input[[2]] &
                     bed_chip[[3]] == bed_input[[3]])
if (!same_coords) {
  stop("ChIP and Input window coordinates do not match (chr/start/end).")
}

#getting normalize chip and input counts by median coverage then log2 chip / input for enrichment
chip_input <- log2((bed_chip[[4]]/medcov_chip + 0.01) / (bed_input[[4]]/medcov_input + 0.01))
print("chip over input")
  

#putting enrichment into datatable
enrich <- data.table(bed_chip[[1]], bed_chip[[2]], bed_chip[[3]], chip_input)
print("enrich")

#uses specified names for enrichment output or defaults to chip file names
if(enr_out != "") {
  enrich_out <- enr_out
} else {
  enrich_out <- paste0(file_path_sans_ext(chip_file), ".enrich")
  }
#writing enrichment to file
write.table(enrich, file = enrich_out, row.names = F, col.names = F, quote = F, sep = "\t")

