# Ping-pong 10-nt z-scores from the overlap profiles (TE, gene and genome-wide)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/get_pingpong_zscores_from_profiles.R
#   (TE z-scores as in the original; gene and global profiles now go through the same calculation)
# Inputs:  ../processed/pingpong/<base>_{TE,gene,global}_reads_overlap_profile_v3.txt   (14_srnaseq_pingpong_overlap_profiles.R)
#          ../../reference/te_consensus/nasuta_group_consesus_repeat_list.txt
# Outputs: ../processed/pingpong/<base>_{TE,gene,global}_zscore_v3.txt   (used by 16)
#          z10, binomial p, diagnostics, prop10 and shift_9/10/11 (for the shape flags in 16)
# z10 = (count at 10 nt - mean of background) / sd of background; background = distances 1-9 and 11-30, no SD floor.
# Binomial p-value: null probability 2/30 (bidirectional 10-nt). TE tables list every TE in the TE list (NA if no reads).
library(data.table)
setDTthreads(18)

### Directories ###
profile_dir <- "../processed/pingpong/"
TE_list_dir <- "../../reference/te_consensus/"

### Files ###
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
TE_list      <- fread(file.path(TE_list_dir, TE_list_file))[[1]]

### Parameters ###
max_shift <- 30
bg_idx    <- c(1:9, 11:max_shift)
min_bg_count_metric <- 1   # only for the bg_covered diagnostic (bins with >= 1 count)

### z-scores and diagnostics from overlap profiles (from get_pingpong_zscores_from_profiles.R) ###
shifts_cols <- paste0("shift_", 1:max_shift)
TE_list_dt  <- data.table(feature = TE_list)
safe_mean   <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd     <- function(x) if (all(is.na(x))) NA_real_ else sd(x,   na.rm = TRUE)
safe_sum    <- function(x) if (all(is.na(x))) NA_real_ else sum(x,  na.rm = TRUE)

zscores_from_profiles <- function(P) {
  shift_mat <- as.matrix(P[, ..shifts_cols])
  if (!is.integer(shift_mat)) mode(shift_mat) <- "numeric"

  k10_vec      <- shift_mat[, 10]
  bg_mat       <- shift_mat[, bg_idx, drop = FALSE]
  mu_bg_vec    <- apply(bg_mat, 1, safe_mean)
  sd_bg_vec    <- apply(bg_mat, 1, safe_sd)
  n_total_vec  <- apply(shift_mat, 1, safe_sum)
  bg_cov_vec   <- apply(bg_mat, 1, function(x) sum(x >= min_bg_count_metric, na.rm = TRUE))
  enrich_vec   <- k10_vec / ifelse(is.finite(mu_bg_vec) & mu_bg_vec > 0, mu_bg_vec, NA_real_)
  prop10_vec   <- ifelse(is.finite(n_total_vec) & n_total_vec > 0, k10_vec / n_total_vec, NA_real_)

  # z10 (raw; no SD floor here; 16 can apply filters)
  z10_vec <- rep(NA_real_, nrow(P))
  reason  <- rep(NA_character_, nrow(P))
  bad_sd  <- !is.finite(sd_bg_vec) | (sd_bg_vec <= 0)
  z10_vec[!bad_sd] <- (k10_vec[!bad_sd] - mu_bg_vec[!bad_sd]) / sd_bg_vec[!bad_sd]
  reason[ bad_sd]  <- ifelse(!is.finite(sd_bg_vec[bad_sd]), "sd_bg_not_finite", "sd_bg_zero_or_negative")

  # Binomial p-value under null p0 = 2/30 (bidirectional 10-nt)
  pval_vec <- rep(NA_real_, nrow(P))
  ok_n     <- is.finite(n_total_vec) & (n_total_vec > 0)
  pval_vec[ok_n] <- vapply(
    which(ok_n),
    function(i) binom.test(k10_vec[i], n_total_vec[i], p = 2/30, alternative = "greater")$p.value,
    numeric(1)
  )

  data.table(
    feature     = P$feature,
    z10         = z10_vec,
    pval_binom  = pval_vec,
    k10         = k10_vec,
    mu_bg       = mu_bg_vec,
    sd_bg       = sd_bg_vec,
    n_total     = n_total_vec,
    bg_covered  = bg_cov_vec,
    enrich      = enrich_vec,
    prop10      = prop10_vec,
    z10_reason  = reason,
    # neighboring bins for the shape flags in 16:
    shift_9     = shift_mat[, 9],
    shift_10    = shift_mat[, 10],
    shift_11    = shift_mat[, 11]
  )
}

### Process all profiles ###
profile_files <- list.files(
  path = profile_dir,
  pattern = "_(TE|gene|global)_reads_overlap_profile_v3\\.txt$",
  full.names = TRUE
)
message("Found ", length(profile_files), " profiles.")

for (pf in profile_files) {
  message("Processing ", basename(pf))
  P <- fread(pf)
  # TEs: list every TE in the TE list, in order (NA if no reads)
  if (grepl("_TE_reads_overlap_profile_v3\\.txt$", pf)) {
    P <- merge(TE_list_dt, P, by = "feature", all.x = TRUE, sort = FALSE)
  }
  Z <- zscores_from_profiles(P)
  out_z <- sub("_reads_overlap_profile_v3\\.txt$", "_zscore_v3.txt", basename(pf))
  fwrite(Z, file = file.path(profile_dir, out_z), sep = "\t", quote = FALSE, na = "NA")
}

message("Ping-pong z-scores saved to ", profile_dir)
