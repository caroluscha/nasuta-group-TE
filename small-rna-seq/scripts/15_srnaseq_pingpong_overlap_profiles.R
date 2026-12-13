# Ping-pong 5-prime overlap profiles per TE
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/pingpong_10bp_overlap_analysis_v3.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)
setDTthreads(20)

### Directories ###
reads_dir <- "../processed/subcounts/size_distr/"
TE_list_dir <- "../../reference/te_consensus/"
output_dir <- "../processed/subcounts/size_distr/"

### TE list (optional, for consistency with previous analyses) ###
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
TE_list <- fread(file.path(TE_list_dir, TE_list_file))[[1]]

### Parameters ###
max_shift <- 30
bg_idx <- c(1:9, 11:max_shift)

# This is ONLY used to *count* how many bg bins have any coverage;
# it does NOT affect z-score math at all.
min_bg_count_metric <- 1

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

### Process all files ###
all_files <- list.files(
  path = reads_dir,
  pattern = "_(TE_assigned|gene_assigned|all)_reads_[0-9]+_[0-9]+bp.txt$",
  full.names = TRUE
) %>% grep(pattern = "_23_30bp_filtered", value = T, invert = T )

for (f in all_files) {
  message("Processing ", f)
  dt <- fread(f)

  # Detect mode and set feature/strand column
  if (grepl("_TE_assigned_reads_", f)) {
    mode <- "TE"
    feature_col <- "TE_name"
    strand_col <- "TE_strand"
    features <- unique(dt[[feature_col]])
    mode_prefix <- "TE"
    out_profile_file <- sub("_TE_assigned_reads_[0-9]+_[0-9]+bp.txt$", "_TE_reads_overlap_profile_v3.txt", basename(f))
    out_zscore_file  <- sub("_TE_assigned_reads_[0-9]+_[0-9]+bp.txt$", "_TE_zscore_v3.txt", basename(f))

  } else if (grepl("_gene_assigned_reads_", f)) {
    mode <- "gene"
    feature_col <- "Gene_name"
    strand_col <- "Gene_strand"
    features <- unique(dt[[feature_col]])
    mode_prefix <- "gene"
    out_profile_file <- sub("_gene_assigned_reads_[0-9]+_[0-9]+bp.txt$", "_gene_reads_overlap_profile_v3.txt", basename(f))
    out_zscore_file  <- sub("_gene_assigned_reads_[0-9]+_[0-9]+bp.txt$", "_gene_zscore_v3.txt", basename(f))

  } else if (grepl("_all_reads_", f)) {
    mode <- "global"
    feature_col <- NULL
    strand_col <- NULL
    features <- NULL
    mode_prefix <- "global"
    out_profile_file <- sub("_all_reads_[0-9]+_[0-9]+bp.txt$", "_global_reads_overlap_profile_v3.txt", basename(f))
    out_zscore_file  <- sub("_all_reads_[0-9]+_[0-9]+bp.txt$", "_global_zscore_v3.txt", basename(f))

  } else {
    stop("Unknown mode for file: ", f)
  }

  profile_tab <- data.table()
  # vectors for z + diagnostics
  z10_vec     <- c()
  pval_vec    <- c()
  k10_vec     <- c()
  mu_vec      <- c()
  sd_raw_vec  <- c()
  ntot_vec    <- c()
  bgcov_vec   <- c()
  enrich_vec  <- c()
  reason_vec  <- c()  # why z10 is NA (if NA)

  if (mode == "global") {
    setnames(dt, c("chr", "start", "end", "read_strand", "read_id"))
    profile_global <- get_pingpong_profile_sparse_bi_global(dt, max_shift)

    k10_g   <- profile_global[10]
    bg_g    <- profile_global[bg_idx]
    n_tot_g <- sum(profile_global, na.rm = TRUE)

    mu_g  <- mean(bg_g, na.rm = TRUE)
    sd_g  <- sd(bg_g, na.rm = TRUE)
    enr_g <- k10_g / ifelse(is.finite(mu_g) && mu_g > 0, mu_g, NA_real_)
    bg_cov_g <- sum(bg_g >= min_bg_count_metric, na.rm = TRUE)

    # z-score (no floor). Only NA when mathematically impossible.
    if (!is.finite(sd_g) || sd_g <= 0) {
      z10 <- NA_real_
      reason <- if (!is.finite(sd_g)) "sd_bg_not_finite" else "sd_bg_zero_or_negative"
      message("  [global] z10=NA (", reason, "); k10=", k10_g, ", mu_bg=", mu_g, ", sd_bg=", sd_g, ", n_total=", n_tot_g, ", bg_covered=", bg_cov_g)
    } else {
      z10 <- (k10_g - mu_g) / sd_g
      reason <- NA_character_
    }

    # Binomial p-value under null p0=2/30 (bidirectional 10-nt)
    pval_binom <- if (n_tot_g > 0) binom.test(k10_g, n_tot_g, p = 2/30, alternative = "greater")$p.value else NA_real_

    profile_tab <- as.data.table(as.list(profile_global))
    features    <- "all_reads"

    z10_vec     <- z10
    pval_vec    <- pval_binom
    k10_vec     <- k10_g
    mu_vec      <- mu_g
    sd_raw_vec  <- sd_g
    ntot_vec    <- n_tot_g
    bgcov_vec   <- bg_cov_g
    enrich_vec  <- enr_g
    reason_vec  <- reason

  } else {
    for (feat in features) {
      message("  Calculating overlap profile and zscores for ", feat)
      dt_feat <- dt[get(feature_col) == feat]

      profile_feat <- if (nrow(dt_feat) < 1) rep(NA_integer_, max_shift)
      else get_pingpong_profile_sparse_bi_feature(dt_feat, max_shift, strand_col)

      if (all(is.na(profile_feat))) {
        # No data
        k10_f <- NA_real_
        bg_f  <- rep(NA_real_, length(bg_idx))
        n_tot_f <- sum(profile_feat, na.rm = TRUE)
        mu_f <- NA_real_; sd_f <- NA_real_; enr_f <- NA_real_
        bg_cov_f <- 0L
        z10_val <- NA_real_
        reason  <- "no_data"
      } else {
        k10_f   <- profile_feat[10]
        bg_f    <- profile_feat[bg_idx]
        n_tot_f <- sum(profile_feat, na.rm = TRUE)
        mu_f  <- mean(bg_f, na.rm = TRUE)
        sd_f  <- sd(bg_f,   na.rm = TRUE)
        enr_f <- k10_f / ifelse(is.finite(mu_f) && mu_f > 0, mu_f, NA_real_)
        bg_cov_f <- sum(bg_f >= min_bg_count_metric, na.rm = TRUE)

        if (!is.finite(sd_f) || sd_f <= 0) {
          z10_val <- NA_real_
          reason  <- if (!is.finite(sd_f)) "sd_bg_not_finite" else "sd_bg_zero_or_negative"
          message("    [", feat, "] z10=NA (", reason, "); k10=", k10_f, ", mu_bg=", mu_f,
                  ", sd_bg=", sd_f, ", n_total=", n_tot_f, ", bg_covered=", bg_cov_f)
        } else {
          z10_val <- (k10_f - mu_f) / sd_f
          reason  <- NA_character_
        }
      }

      # Binomial p-value under null p0=2/30 (bidirectional)
      pval_val <- if (is.finite(n_tot_f) && n_tot_f > 0) {
        binom.test(k10_f, n_tot_f, p = 2/30, alternative = "greater")$p.value
      } else NA_real_

      z10_vec     <- c(z10_vec,     z10_val)
      pval_vec    <- c(pval_vec,    pval_val)
      k10_vec     <- c(k10_vec,     k10_f)
      mu_vec      <- c(mu_vec,      mu_f)
      sd_raw_vec  <- c(sd_raw_vec,  sd_f)
      ntot_vec    <- c(ntot_vec,    n_tot_f)
      bgcov_vec   <- c(bgcov_vec,   bg_cov_f)
      enrich_vec  <- c(enrich_vec,  enr_f)
      reason_vec  <- c(reason_vec,  reason)

      profile_tab <- rbind(profile_tab, as.data.table(as.list(profile_feat)))
    }
  }

  # Write profiles
  profile_tab <- cbind(data.table(feature = if (is.null(features)) NA_character_ else features), profile_tab)
  setnames(profile_tab, c("feature", paste0("shift_", 1:max_shift)))
  fwrite(profile_tab, file = file.path(reads_dir, out_profile_file), sep = "\t", col.names = TRUE, quote = FALSE)

  # Write z10 + diagnostics
  zscore_tab <- data.table(
    feature     = if (is.null(features)) NA_character_ else features,
    z10         = z10_vec,         # NA only when math makes it impossible
    pval_binom  = pval_vec,        # binomial test p-value (p0=2/30)
    k10         = k10_vec,         # count at shift 10
    mu_bg       = mu_vec,          # mean(bg bins)
    sd_bg       = sd_raw_vec,      # sd(bg bins), no floor
    n_total     = ntot_vec,        # sum(profile[1:30])
    bg_covered  = bgcov_vec,       # # bg bins with >=1 count (for diagnostics)
    enrich      = enrich_vec,      # k10 / mu_bg (diagnostic only)
    z10_reason  = reason_vec       # why z10 is NA (if NA)
  )
  fwrite(zscore_tab, file = file.path(reads_dir, out_zscore_file), sep = "\t", col.names = TRUE, quote = FALSE)
}
