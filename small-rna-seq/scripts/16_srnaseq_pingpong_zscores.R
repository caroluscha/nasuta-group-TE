#!/usr/bin/env Rscript
# Ping-pong z-scores from overlap profiles
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/get_pingpong_zscores_from_profiles.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
setDTthreads(18)

### ---- Directories ----
size_dir    <- "../processed/subcounts/size_distr/"  # profiles live here; we also write zscore files here
TE_list_dir <- "../../reference/te_consensus/"

### ---- Files ----
TE_list_file <- "nasuta_group_consesus_repeat_list.txt"
TE_list      <- fread(file.path(TE_list_dir, TE_list_file))[[1]]
TE_list_dt   <- data.table(feature = TE_list)

### ---- Parameters ----
max_shift <- 30
bg_idx    <- c(1:9, 11:max_shift)
min_bg_count_metric <- 1   # for bg_covered: counts ≥ this threshold

# Helpers
shifts_cols <- paste0("shift_", 1:max_shift)
col_exists  <- function(dt, cols) all(cols %in% names(dt))
safe_mean   <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd     <- function(x) if (all(is.na(x))) NA_real_ else sd(x,   na.rm = TRUE)
safe_sum    <- function(x) if (all(is.na(x))) NA_real_ else sum(x,  na.rm = TRUE)

# ---- Find input profile files (TE consensus ONLY) ----
TE_profile_files <- list.files(
  path = size_dir,
  pattern = "_TE_reads_overlap_profile_v3.txt$",
  full.names = TRUE
) %>% grep(pattern = "_23_30bp_filtered", value = T, invert = T)

# if (!length(TE_profile_files)) {
#   stop("No consensus TE profile files found in: ", normalizePath(size_dir))
# }

# # Optional nudge if non-consensus TE profiles exist (ignored)
# te_nonconsensus <- list.files(
#   path = size_dir,
#   pattern = "_23_30bp_.*_TE_reads_overlap_profile_v3\\.txt$",
#   full.names = TRUE
# )
# if (length(te_nonconsensus)) {
#   message("NOTE: Found ", length(te_nonconsensus),
#           " non-consensus TE profile(s) but will IGNORE them. Require consensus profiles only.")
# }

# # GLOBAL profiles (disabled for now)
# GLOBAL_profile_files <- list.files(
#   path = size_dir,
#   pattern = "_23_30bp_.*_global_reads_overlap_profile_v3\\.txt$",
#   full.names = TRUE
# )

message("Found ", length(TE_profile_files), "TE profiles.")

# -------------- TE: compute z & diagnostics from profiles --------------
for (pf in TE_profile_files) {
  message("Processing TE profile: ", basename(pf))
  P <- fread(pf)
  if (!"feature" %in% names(P)) stop("Profile missing 'feature' column: ", pf)
  if (!col_exists(P, shifts_cols)) stop("Profile missing shift columns 1..", max_shift, ": ", pf)

  # Align to TE list (keep order; include missing as NA)
  P <- merge(TE_list_dt, P, by = "feature", all.x = TRUE, sort = FALSE)

  # Compute metrics row-wise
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

  # z10 (raw; no SD floor here — filtering script can impose sd_floor)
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

  # Pull neighboring bins for downstream shape flags
  shift9  <- shift_mat[, 9]
  shift10 <- shift_mat[, 10]
  shift11 <- shift_mat[, 11]

  # Assemble output table
  Z <- data.table(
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
    # neighbors embedded for downstream flags:
    shift_9     = shift9,
    shift_10    = shift10,
    shift_11    = shift11
  )

  # Write zscore file next to the profile file
  out_z <- sub("_TE_reads_overlap_profile_v3\\.txt$", "_TE_zscore_v3.txt", basename(pf))
  fwrite(Z, file = file.path(size_dir, out_z), sep = "\t", quote = FALSE, na = "NA")
}

# # -------------- GLOBAL: compute z & diagnostics from profiles (DISABLED) --------------
# for (pf in GLOBAL_profile_files) {
#   message("Processing GLOBAL profile: ", basename(pf))
#   P <- fread(pf)
#   if (!"feature" %in% names(P)) P[, feature := "all_reads"]
#   if (!col_exists(P, shifts_cols)) stop("Global profile missing shift columns: ", pf)
#   shift_mat <- as.matrix(P[, ..shifts_cols])
#   if (!is.integer(shift_mat)) mode(shift_mat) <- "numeric"
#   k10_vec      <- shift_mat[, 10]
#   bg_mat       <- shift_mat[, bg_idx, drop = FALSE]
#   mu_bg_vec    <- apply(bg_mat, 1, safe_mean)
#   sd_bg_vec    <- apply(bg_mat, 1, safe_sd)
#   n_total_vec  <- apply(shift_mat, 1, safe_sum)
#   bg_cov_vec   <- apply(bg_mat, 1, function(x) sum(x >= min_bg_count_metric, na.rm = TRUE))
#   enrich_vec   <- k10_vec / ifelse(is.finite(mu_bg_vec) & mu_bg_vec > 0, mu_bg_vec, NA_real_)
#   prop10_vec   <- ifelse(is.finite(n_total_vec) & n_total_vec > 0, k10_vec / n_total_vec, NA_real_)
#   z10_vec <- rep(NA_real_, nrow(P))
#   reason  <- rep(NA_character_, nrow(P))
#   bad_sd  <- !is.finite(sd_bg_vec) | (sd_bg_vec <= 0)
#   z10_vec[!bad_sd] <- (k10_vec[!bad_sd] - mu_bg_vec[!bad_sd]) / sd_bg_vec[!bad_sd]
#   reason[ bad_sd]  <- ifelse(!is.finite(sd_bg_vec[bad_sd]), "sd_bg_not_finite", "sd_bg_zero_or_negative")
#   pval_vec <- rep(NA_real_, nrow(P))
#   ok_n     <- is.finite(n_total_vec) & (n_total_vec > 0)
#   pval_vec[ok_n] <- vapply(
#     which(ok_n),
#     function(i) binom.test(k10_vec[i], n_total_vec[i], p = 2/30, alternative = "greater")$p.value,
#     numeric(1)
#   )
#   Zg <- data.table(
#     feature     = P$feature,
#     z10         = z10_vec,
#     pval_binom  = pval_vec,
#     k10         = k10_vec,
#     mu_bg       = mu_bg_vec,
#     sd_bg       = sd_bg_vec,
#     n_total     = n_total_vec,
#     bg_covered  = bg_cov_vec,
#     enrich      = enrich_vec,
#     prop10      = prop10_vec,
#     z10_reason  = reason
#   )
#   out_zg <- sub("_global_reads_overlap_profile_v3\\.txt$", "_global_zscore_v3.txt", basename(pf))
#   fwrite(Zg, file = file.path(size_dir, out_zg), sep = "\t", quote = FALSE, na = "NA")
# }

message("Done computing z-scores from TE profiles (no filtering).")
