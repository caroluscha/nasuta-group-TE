# Ping-pong: 5-prime overlap profiles (TE, gene and genome-wide). z-scores are calculated from these in 15.
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/pingpong_10bp_overlap_analysis_v3.R (profile part)
# Inputs:  ../processed/read_feature_assignment/<base>_{TE_assigned,gene_assigned,all}_reads_23_30bp.txt  (12_srnaseq_assign_reads.sh)
# Outputs: ../processed/pingpong/<base>_{TE,gene,global}_reads_overlap_profile_v3.txt
#          (per TE / gene / all reads: counts of sense/antisense 5-prime distances 1-30 nt; used by 15)
library(data.table)
setDTthreads(20)

### Directories ###
reads_dir <- "../processed/read_feature_assignment/"
output_dir <- "../processed/pingpong/"
dir.create(output_dir, recursive = T, showWarnings = F)


### Parameters ###
max_shift <- 30


### multiplicity-aware, bidirectional, RAM-safe (feature mode) ----
get_pingpong_profile_sparse_bi_feature <- function(dt, max_shift=30, strand_col=NULL) {
  if (is.null(strand_col)) stop("strand_col must be provided")
  if (nrow(dt) == 0L) return(integer(max_shift))
  dt[, fivep := ifelse(read_strand == "+", start, end - 1L)]
  sense <- dt[read_strand == get(strand_col), .(N = .N), by = .(chr, fivep)]
  anti  <- dt[read_strand != get(strand_col), .(N = .N), by = .(chr, fivep)]
  if (nrow(sense) == 0L || nrow(anti) == 0L) return(integer(max_shift))

  setkey(sense, chr, fivep); setkey(anti, chr, fivep)
  prof <- integer(max_shift)
  chrs <- intersect(unique(sense$chr), unique(anti$chr))

  for (cc in chrs) {
    s_chr <- sense[.(cc)]
    a_chr <- anti[.(cc)]
    if (!nrow(s_chr) || !nrow(a_chr)) next

    pos_s <- s_chr$fivep
    cnt_s <- s_chr$N

    for (i in seq_len(nrow(a_chr))) {
      a_pos <- a_chr$fivep[i]; a_cnt <- a_chr$N[i]
      lo <- a_pos - (max_shift - 1L)
      hi <- a_pos + (max_shift - 1L)
      left  <- findInterval(lo - 1L, pos_s) + 1L
      right <- findInterval(hi,        pos_s)
      if (right < left) next
      idx <- left:right
      d <- abs(pos_s[idx] - a_pos) + 1L  # 1..max_shift
      keep <- d <= max_shift
      if (any(keep)) {
        prof[d[keep]] <- prof[d[keep]] + cnt_s[idx[keep]] * a_cnt
      }
    }
  }
  prof
}

### multiplicity-aware, bidirectional, RAM-safe (global mode) ----
get_pingpong_profile_sparse_bi_global <- function(dt, max_shift=30) {
  if (nrow(dt) == 0L) return(integer(max_shift))
  dt[, fivep := ifelse(read_strand == "+", start, end - 1L)]
  sense <- dt[read_strand == "+", .(N = .N), by = .(chr, fivep)]
  anti  <- dt[read_strand == "-", .(N = .N), by = .(chr, fivep)]
  if (nrow(sense) == 0L || nrow(anti) == 0L) return(integer(max_shift))

  setkey(sense, chr, fivep); setkey(anti, chr, fivep)
  prof <- integer(max_shift)
  chrs <- intersect(unique(sense$chr), unique(anti$chr))

  for (cc in chrs) {
    s_chr <- sense[.(cc)]
    a_chr <- anti[.(cc)]
    if (!nrow(s_chr) || !nrow(a_chr)) next

    pos_s <- s_chr$fivep
    cnt_s <- s_chr$N

    for (i in seq_len(nrow(a_chr))) {
      a_pos <- a_chr$fivep[i]; a_cnt <- a_chr$N[i]
      lo <- a_pos - (max_shift - 1L)
      hi <- a_pos + (max_shift - 1L)
      left  <- findInterval(lo - 1L, pos_s) + 1L
      right <- findInterval(hi,        pos_s)
      if (right < left) next
      idx <- left:right
      d <- abs(pos_s[idx] - a_pos) + 1L
      keep <- d <= max_shift
      if (any(keep)) {
        prof[d[keep]] <- prof[d[keep]] + cnt_s[idx[keep]] * a_cnt
      }
    }
  }
  prof
}


shifts_cols <- paste0("shift_", 1:max_shift)

### Process all files ###
all_files <- list.files(
  path = reads_dir,
  pattern = "_(TE_assigned|gene_assigned|all)_reads_[0-9]+_[0-9]+bp.txt$",
  full.names = TRUE
)

for (f in all_files) {
  message("Processing ", f)
  dt <- fread(f)

  # Detect mode and set feature/strand column
  if (grepl("_TE_assigned_reads_", f)) {
    mode <- "TE"
    feature_col <- "TE_name"
    strand_col <- "TE_strand"
    features <- unique(dt[[feature_col]])
    out_profile_file <- sub("_TE_assigned_reads_[0-9]+_[0-9]+bp.txt$", "_TE_reads_overlap_profile_v3.txt", basename(f))

  } else if (grepl("_gene_assigned_reads_", f)) {
    mode <- "gene"
    feature_col <- "Gene_name"
    strand_col <- "Gene_strand"
    features <- unique(dt[[feature_col]])
    out_profile_file <- sub("_gene_assigned_reads_[0-9]+_[0-9]+bp.txt$", "_gene_reads_overlap_profile_v3.txt", basename(f))

  } else if (grepl("_all_reads_", f)) {
    mode <- "global"
    feature_col <- NULL
    strand_col <- NULL
    features <- NULL
    out_profile_file <- sub("_all_reads_[0-9]+_[0-9]+bp.txt$", "_global_reads_overlap_profile_v3.txt", basename(f))

  } else {
    stop("Unknown mode for file: ", f)
  }

  ### Overlap profiles ###
  if (mode == "global") {
    setnames(dt, c("chr", "start", "end", "read_strand", "read_id"))
    profile_tab <- as.data.table(as.list(get_pingpong_profile_sparse_bi_global(dt, max_shift)))
    features    <- "all_reads"
  } else {
    profile_tab <- data.table()
    for (feat in features) {
      message("  Calculating overlap profile for ", feat)
      dt_feat <- dt[get(feature_col) == feat]
      profile_feat <- if (nrow(dt_feat) < 1) rep(NA_integer_, max_shift)
                      else get_pingpong_profile_sparse_bi_feature(dt_feat, max_shift, strand_col)
      profile_tab <- rbind(profile_tab, as.data.table(as.list(profile_feat)))
    }
  }
  profile_tab <- cbind(data.table(feature = features), profile_tab)
  setnames(profile_tab, c("feature", shifts_cols))
  fwrite(profile_tab, file = file.path(output_dir, out_profile_file), sep = "\t", col.names = TRUE, quote = FALSE)

}

message("Ping-pong profiles saved to ", output_dir)
