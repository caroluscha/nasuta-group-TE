#!/usr/bin/env Rscript
# Ping-pong z-score tables (replicate averages, weighted, filtered)
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/processing_data/get_pingpong_zscores_avgs.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
setDTthreads(20)
options(datatable.integer64 = "double")
### ---- Directories ----
zscore_dir        <- "../processed/subcounts/size_distr/"
TE_list_dir       <- "../../reference/te_consensus/"
sRNA_metadata_dir <- "../../reference/metadata/"
tables_dir        <- "../../reference/tables/"
CPM_dir           <- "../processed/CPM/repeat/"

### ---- Files ----
TE_list_file       <- "nasuta_group_consesus_repeat_list.txt"
sRNA_metadata_file <- "srnaseq_metadata.tsv"

# Inputs: zscore files produced from profiles (no profiles are written here)
TE_zscore_files     <- list.files(path = zscore_dir, pattern = "_TE_zscore_v3\\.txt$", full.names = TRUE) %>%
  grep(pattern = "_23_30bp_filtered", value = T, invert = T)
global_zscore_files <- list.files(path = zscore_dir, pattern = "_global_zscore_v3\\.txt$", full.names = TRUE) %>%
  grep(pattern = "_23_30bp_filtered", value = T, invert = T)

CPM_reps_files <- list.files(
  path = CPM_dir,
  pattern = "_23_30bp_CPM_repeat_reps_nolog_miRNA_norm.txt$",
  full.names = TRUE
)

# Output file names (tables_dir)
out_global_zscores_avg_file              <- "global_piRNA_pingpong_zscores_avg_v3.txt"
out_TE_weighted_zscore_reps_file         <- "TE_piRNA_pingpong_zscores_weighted_reps_v3_unfiltered.txt"
out_TE_zscore_reps_file                  <- "TE_piRNA_pingpong_zscores_reps_v3_unfiltered.txt"
out_TE_weighted_zscore_avg_file          <- "TE_piRNA_pingpong_zscores_weighted_avg_v3_unfiltered.txt"
out_TE_zscore_avg_file                   <- "TE_piRNA_pingpong_zscores_avg_v3_unfiltered.txt"

out_TE_weighted_zscore_reps_filt_file    <- "TE_piRNA_pingpong_zscores_weighted_reps_v3_FILTERED.txt"
out_TE_zscore_reps_filt_file             <- "TE_piRNA_pingpong_zscores_reps_v3_FILTERED.txt"
out_TE_weighted_zscore_avg_filt_file     <- "TE_piRNA_pingpong_zscores_weighted_avg_v3_FILTERED.txt"
out_TE_zscore_avg_filt_file              <- "TE_piRNA_pingpong_zscores_avg_v3_FILTERED.txt"

# QC folder (in size_distr)
out_TE_qc_diagnostics_dir <- file.path(zscore_dir, "postfilter_qc_v3")
if (!dir.exists(out_TE_qc_diagnostics_dir)) dir.create(out_TE_qc_diagnostics_dir, showWarnings = FALSE, recursive = TRUE)
# Optional: clear old QC runs
qc_old <- list.files(out_TE_qc_diagnostics_dir, full.names = TRUE)
if (length(qc_old)) unlink(qc_old, recursive = TRUE, force = TRUE)

### ---- Parameters / thresholds ----
# Hard filters (support-only)
min_total_pairs       <- 150   # coverage across all shifts
min_peak_count        <- 10    # mass at shift 10

# Variance floor for z-score (stabilize; low variance is a flag, not a fail)
sd_floor              <- 1.0   # sd_used = max(sd_bg, sd_floor)

# Flags (annotations only; do not drop)
min_enrich_flag       <- 3.0   # LowEnrich
highz_thresh          <- 4.0   # used in HighZ_LowEnrich, TinyPeakHighZ
tiny_peak_k10_thresh  <- 12    # TinyPeakHighZ
prop10_low            <- 0.08  # k10 / n_total vs null ~ 0.0667

# Shoulder notes/flags
needle_ratio_max      <- 0.15  # Needle10 if max(k9,k11)/k10 ≤ 0.15
big_shoulder_ratio_min<- 0.70  # BigShoulder10 if ratio ≥ 0.70 AND neighbor > 1.5×bg
shoulder_bg_mult      <- 1.5

# Background annotations (flags only)
bg_thin_thresh        <- 4     # BgThin if bg_covered < 4
bg_mean_low_thresh    <- 1.0   # BgMeanLow if mu_bg < 1.0
sd_bg_low_thresh      <- 1.0   # BgLeverageLowSD if sd_bg < 1.0

# Pairwise replicate agreement (for QC flags)
z_small_ignore        <- 2.5
z_sign_min            <- 3.0
delta_z_abs           <- 6.0
delta_z_rel_frac      <- 0.35
z_diff_min_mag        <- 3.0
rep_ratio_delta_thr   <- 0.20  # for RepShapeMismatch (uses ratio_neighbor or BigShoulder10)

# Sample-level replicate QC thresholds
discordant_rate_thresh     <- 0.20
shape_mismatch_rate_thresh <- 0.20
min_rep_cor                <- 0.60

# Averaging-only tunables (FILTERED averages only)
avg_opp_sign_gap      <- 2.0    # if opposite signs AND |z1 - z2| > this -> NA
avg_hi_keep_min       <- 30.0   # KEEP if both |z| >= this (same sign)
avg_ratio_order_thr   <- 10.0   # order-of-magnitude threshold (e.g., 2 vs 20)
avg_ratio_skip_below  <- 2.0    # skip ratio rule if BOTH |z| < 2
avg_high_vs_tiny_thr  <- 3.0    # if max|z| >= 30 and min|z| < this -> NA

# Geometry
max_shift <- 30
bg_idx <- c(1:9, 11:max_shift)

# --- NEW (triplet sanity tunables) ---
offset_ratio_thr    <- 1.20   # flag if max(k9,k11)/k10 >= this (≈ 20% dominance of neighbor)
triplet_power_min   <- 100    # only highlight triplet flags when k9+k10+k11 >= this

### ---- Helpers ----
get_or_na <- function(DT, col, na = NA) if (col %in% names(DT)) DT[[col]] else rep(na, nrow(DT))
fmt_fixed <- function(x, digits = 6) ifelse(is.na(x), NA_character_, formatC(x, format = "f", digits = digits))
find_one <- function(files, lib) {
  cand <- grep(lib, files, value = TRUE)
  if (length(cand) != 1L) stop("File not found/ambiguous for lib: ", lib)
  cand
}
# Safe writer: prints NA as "NA" and converts "" -> NA in character cols
fw <- function(DT, path) {
  if (!is.data.table(DT)) DT <- as.data.table(DT)
  charcols <- names(DT)[vapply(DT, is.character, logical(1))]
  if (length(charcols)) {
    for (cc in charcols) {
      ix <- which(DT[[cc]] == "")
      if (length(ix)) set(DT, i = ix, j = cc, value = NA_character_)
    }
  }
  fwrite(DT, file = path, sep = "\t", quote = FALSE, na = "NA")
}

### ---- Load inputs ----
sRNA_metadata <- fread(file.path(sRNA_metadata_dir, sRNA_metadata_file))
TE_list_tab   <- fread(file.path(TE_list_dir, TE_list_file))
TE_list_dt    <- data.table(feature = TE_list_tab$V1)
TE_order_vec  <- TE_list_tab$V1

species_tissue <- c("alb_ova","alb_tes",
                    "nas_ova","nas_tes",
                    "kep_ova","kep_tes",
                    "sul_ova","sul_tes",
                    "pal_ova","pal_tes")

# Holders (unfiltered)
global_zscore_avgs_tab      <- data.table()
TE_zscore_reps_tab          <- data.table(feature = TE_list_tab$V1)
TE_zscore_weighted_reps_tab <- data.table(feature = TE_list_tab$V1)
TE_zscore_avg_tab           <- data.table(feature = TE_list_tab$V1)
TE_zscore_weighted_avg_tab  <- data.table(feature = TE_list_tab$V1)

# Holders (filtered)
TE_zscore_reps_tab_filt          <- data.table(feature = TE_list_tab$V1)
TE_zscore_weighted_reps_tab_filt <- data.table(feature = TE_list_tab$V1)
TE_zscore_avg_tab_filt           <- data.table(feature = TE_list_tab$V1)
TE_zscore_weighted_avg_tab_filt  <- data.table(feature = TE_list_tab$V1)

# Sample-level summary holder
replicate_qc_summary_tab <- data.table()

### ---- main loops ----
for (i in seq_along(species_tissue)) {
  spec_tis <- species_tissue[[i]]
  spec_tis_meta <- sRNA_metadata[Species_Tissue == spec_tis]
  spec <- unique(spec_tis_meta$Species)

  # CPM (per replicate)
  CPM_file <- grep(spec, CPM_reps_files, value = TRUE)
  if (length(CPM_file) != 1L) stop("CPM file not found/ambiguous for species: ", spec)
  spec_CPM_tab <- fread(CPM_file)
  setnames(spec_CPM_tab, "Geneid", "feature")
  spec_TE_CPM_tab <- merge(TE_list_dt, spec_CPM_tab, by = "feature", all.x = TRUE, sort = FALSE)

  # Per-species/tissue temp holders
  TE_zscore_spec_tis_unf    <- data.table(feature = TE_list_tab$V1)
  TE_zscore_spec_tis_w_unf  <- data.table(feature = TE_list_tab$V1)
  TE_zscore_spec_tis_filt   <- data.table(feature = TE_list_tab$V1)
  TE_zscore_spec_tis_w_filt <- data.table(feature = TE_list_tab$V1)

  # Shape/ratio holders (for pairwise QC)
  TE_ratio_spec_tis       <- data.table(feature = TE_list_tab$V1)
  TE_bigshoulder_spec_tis <- data.table(feature = TE_list_tab$V1)

  global_vals <- c()

  for (j in seq_len(nrow(spec_tis_meta))) {
    lib       <- spec_tis_meta$Library[j]
    rep_num   <- spec_tis_meta$Replicate[j]
    repli     <- paste0(spec_tis, "_", rep_num)   # column name stem
    rep_label <- paste0(repli, "_", lib)          # filename stem

    # CPM vector for weighting
    CPM_vec <- spec_TE_CPM_tab[[repli]] %>% log2()
    CPM_vec[CPM_vec < 0] <- NA_real_

    # --- GLOBAL z (carry through unmodified for averaging) ---
    global_file <- find_one(global_zscore_files, lib)
    global_z <- fread(global_file)
    global_vals <- c(global_vals, global_z$z10[1])

    # --- TE z (from zscore files) ---
    TE_file <- find_one(TE_zscore_files, lib)
    TE_z <- merge(TE_list_dt, fread(TE_file), by = "feature", all.x = TRUE, sort = FALSE)

    # BH if missing
    if (!"p_adj" %in% names(TE_z)) {
      TE_z[, p_adj := if (all(is.na(pval_binom))) NA_real_ else p.adjust(pval_binom, "BH")]
    }

    # Ensure neighbors present
    if (!all(c("shift_9","shift_10","shift_11") %in% names(TE_z))) {
      stop("zscore file missing neighbor shifts (9/10/11). Re-run profile->zscore step.")
    }

    k9   <- TE_z$shift_9
    k10v <- TE_z$shift_10
    k11  <- TE_z$shift_11

    # ---- Derive/normalize metrics ----
    TE_z[, prop10 := fifelse(n_total > 0, k10 / n_total, NA_real_)]
    TE_z[, enrich := k10 / pmax(mu_bg, 1e-9)]

    # Variance floor for z-score (flag, not fail)
    TE_z[, sd_used := pmax(sd_bg, sd_floor)]
    TE_z[, z10 := fifelse(is.finite(mu_bg) & is.finite(sd_used) & (sd_used > 0),
                          (k10 - mu_bg) / sd_used, NA_real_)]

    # ---- Hard PASS (support-only) ----
    TE_z[, PASS_post :=
           is.finite(n_total) & (n_total >= min_total_pairs) &
           is.finite(k10)     & (k10     >= min_peak_count)  &
           is.finite(mu_bg)   & (mu_bg   > 0)]

    TE_z[, fail_reason := NA_character_]
    TE_z[PASS_post == FALSE, fail_reason :=
           paste0(
             ifelse(!is.finite(n_total) | n_total < min_total_pairs, "low_total;",  ""),
             ifelse(!is.finite(k10)     | k10     < min_peak_count,  "low_peak;",   ""),
             ifelse(!is.finite(mu_bg)   | mu_bg   <= 0,              "bg_mean_zero;","")
           )]

    # ---- Per-rep flags ----
    ratio_neighbor_vec     <- ifelse(k10v > 0, pmax(k9, k11) / k10v, NA_real_)
    Needle10_vec           <- ratio_neighbor_vec <= needle_ratio_max
    BigShoulder10_vec      <- (ratio_neighbor_vec >= big_shoulder_ratio_min) &
      ( (k9 > shoulder_bg_mult * TE_z$mu_bg) | (k11 > shoulder_bg_mult * TE_z$mu_bg) )
    # NEW (triplet sanity): flag if 9 or 11 dominates 10 by ≥20% (tunable)
    triplet_total_vec      <- k9 + k10v + k11
    OffsetSuspect_vec      <- (ratio_neighbor_vec >= offset_ratio_thr) & (triplet_total_vec >= triplet_power_min)

    TE_z[, `:=`(
      ratio_neighbor      = ratio_neighbor_vec,
      Needle10            = Needle10_vec,
      BigShoulder10       = BigShoulder10_vec,
      total_9_11_10       = triplet_total_vec,   # NEW: per-TE triplet power
      OffsetSuspect       = OffsetSuspect_vec,   # NEW: 9/11 dominates 10
      NotSigBH            = p_adj >= 0.05,
      LowEnrich           = enrich < min_enrich_flag,
      HighZ_LowEnrich     = (z10 >= highz_thresh) & (enrich < min_enrich_flag),
      TinyPeakHighZ       = (k10 <= tiny_peak_k10_thresh) & (z10 >= highz_thresh),
      LowInfoButSig       = (n_total < 200) & (p_adj < 0.05),
      LowProp10           = fifelse(is.finite(n_total) & n_total > 0, (k10 / n_total) < prop10_low, NA),
      # Background annotations
      BgVarZero           = sd_bg == 0,
      BgLeverageLowSD     = sd_bg < sd_bg_low_thresh,
      BgThin              = bg_covered < bg_thin_thresh,
      BgMeanLow           = is.finite(mu_bg) & (mu_bg < bg_mean_low_thresh)
    )]

    # store per-rep shape metrics for pairwise later
    TE_ratio_spec_tis[       , (repli) := ratio_neighbor_vec]
    TE_bigshoulder_spec_tis[ , (repli) := BigShoulder10_vec]

    # ---- Row-wise flag string (robust) ----
    flag_cols <- c(
      "NotSigBH","LowEnrich","HighZ_LowEnrich","TinyPeakHighZ",
      "LowInfoButSig","LowProp10",
      "BgVarZero","BgLeverageLowSD","BgThin","BgMeanLow",
      "Needle10","BigShoulder10",
      "OffsetSuspect"            # NEW
    )
    for (cc in flag_cols) if (!cc %in% names(TE_z)) TE_z[[cc]] <- FALSE
    flag_df <- as.data.frame(TE_z[, ..flag_cols])
    flag_df[] <- lapply(flag_df, function(x) x %in% TRUE)
    flag_mat <- as.matrix(flag_df)
    flags_vec <- apply(flag_mat, 1, function(row) {
      labs <- flag_cols[row]
      if (length(labs)) paste(labs, collapse = ";") else NA_character_
    })
    TE_z[, flags := flags_vec]

    # ---- Save per-replicate diagnostics ----
    diag_out <- data.table(
      feature        = TE_z$feature,
      z10            = TE_z$z10,         # floored z
      pval_binom     = TE_z$pval_binom,
      p_adj          = TE_z$p_adj,
      k10            = TE_z$k10,
      mu_bg          = TE_z$mu_bg,
      sd_bg          = TE_z$sd_bg,
      sd_used        = TE_z$sd_used,     # shows floor use
      n_total        = TE_z$n_total,
      bg_covered     = TE_z$bg_covered,
      enrich         = TE_z$enrich,
      prop10         = TE_z$prop10,
      shift_9        = k9,
      shift_10       = k10v,
      shift_11       = k11,
      total_9_11_10  = TE_z$total_9_11_10,  # NEW
      ratio_neighbor = TE_z$ratio_neighbor,
      Needle10       = TE_z$Needle10,
      BigShoulder10  = TE_z$BigShoulder10,
      OffsetSuspect  = TE_z$OffsetSuspect,   # NEW
      PASS_post      = TE_z$PASS_post,
      fail_reason    = TE_z$fail_reason,
      flags          = TE_z$flags
    )

    diag_out[, ord := match(feature, TE_order_vec)]
    setorder(diag_out, ord)
    diag_out[, ord := NULL]

    fw(diag_out, file.path(out_TE_qc_diagnostics_dir, paste0(repli, "_", lib, "_TE_zscore_v3_postfilter_diag.txt")))

    # --- NEW: Global 9/10/11 summary per replicate (for quick sanity) ---
    global_triplet_sum <- data.table(
      repli = repli,
      library = lib,
      n9  = sum(k9,  na.rm = TRUE),
      n10 = sum(k10v, na.rm = TRUE),
      n11 = sum(k11, na.rm = TRUE)
    )
    global_triplet_sum[, ratio10_vs_avg911 := n10 / pmax(1, (n9 + n11) / 2)]
    fw(global_triplet_sum, file.path(out_TE_qc_diagnostics_dir, paste0(repli, "_", lib, "_global_9_10_11_summary.txt")))

    # --- NEW: Powered per-TE triplet table (easy to inspect offset suspects) ---
    triplet_qc_pow <- diag_out[ total_9_11_10 >= triplet_power_min,
                                .(feature, shift_9, shift_10, shift_11,
                                  total_9_11_10, ratio_neighbor, OffsetSuspect) ]
    fw(triplet_qc_pow, file.path(out_TE_qc_diagnostics_dir, paste0(repli, "_", lib, "_TE_triplet_qc_powered.txt")))

    # ---- Fill matrices (UNFILTERED) with floored z ----
    TE_zscore_spec_tis_unf[ , (repli) := TE_z$z10]
    TE_zscore_spec_tis_w_unf[ , (repli) := TE_z$z10 * CPM_vec]

    # ---- Fill matrices (FILTERED by PASS_post) ----
    z_filtered <- ifelse(TE_z$PASS_post, TE_z$z10, NA_real_)
    TE_zscore_spec_tis_filt[ , (repli) := z_filtered]
    TE_zscore_spec_tis_w_filt[ , (repli) := z_filtered * CPM_vec]
  } # end replicate loop

  # ---- Global avg (unfiltered) ----
  global_zscore_avgs_tab <- rbind(
    global_zscore_avgs_tab,
    data.table(feature = "all_reads",
               zscore_avg = mean(global_vals, na.rm = TRUE),
               Species_Tissue = spec_tis)
  )

  # ---- Bind per-species/tissue columns + AVERAGES ----
  # UNFILTERED (simple rowMeans, as before)
  TE_zscore_reps_tab          <- cbind(TE_zscore_reps_tab,          TE_zscore_spec_tis_unf[ , -1])
  TE_zscore_weighted_reps_tab <- cbind(TE_zscore_weighted_reps_tab, TE_zscore_spec_tis_w_unf[ , -1])
  TE_zscore_avg_tab[ , (spec_tis) := rowMeans(TE_zscore_spec_tis_unf[ , -1], na.rm = TRUE)]
  TE_zscore_weighted_avg_tab[ , (spec_tis) := rowMeans(TE_zscore_spec_tis_w_unf[ , -1], na.rm = TRUE)]

  # FILTERED replicate matrices
  TE_zscore_reps_tab_filt          <- cbind(TE_zscore_reps_tab_filt,          TE_zscore_spec_tis_filt[ , -1])
  TE_zscore_weighted_reps_tab_filt <- cbind(TE_zscore_weighted_reps_tab_filt, TE_zscore_spec_tis_w_filt[ , -1])

  # ----- AVERAGING-ONLY FILTERS (apply to FILTERED averages) -----
  rep_cols_f <- setdiff(names(TE_zscore_spec_tis_filt), "feature")
  if (length(rep_cols_f) == 2) {
    z1 <- TE_zscore_spec_tis_filt[[ rep_cols_f[1] ]]
    z2 <- TE_zscore_spec_tis_filt[[ rep_cols_f[2] ]]

    both_present <- !(is.na(z1) | is.na(z2))
    same_sign    <- sign(z1) == sign(z2)
    opp_sign_gap <- (sign(z1) != sign(z2)) & (abs(z1 - z2) > avg_opp_sign_gap)

    minmag <- pmin(abs(z1), abs(z2))
    maxmag <- pmax(abs(z1), abs(z2))

    # Keep strong pairs if both >= avg_hi_keep_min and same sign
    keep_strong <- same_sign & (minmag >= avg_hi_keep_min)

    # Ratio-gap rule: apply UNLESS BOTH reps are >= 30, and skip if BOTH < 2
    ratio_applicable <- both_present &
      !((abs(z1) >= avg_hi_keep_min) & (abs(z2) >= avg_hi_keep_min)) &
      !((abs(z1) < avg_ratio_skip_below) & (abs(z2) < avg_ratio_skip_below))
    zero_big_gap  <- ratio_applicable & (minmag == 0) & (maxmag > 0)
    ratio_big_gap <- ratio_applicable & (minmag > 0) & ((maxmag / minmag) >= avg_ratio_order_thr)
    big_gap_any   <- zero_big_gap | ratio_big_gap

    # high-vs-tiny guard (ignore the "both >=30" exemption)
    high_vs_tiny <- both_present & (maxmag >= avg_hi_keep_min) & (minmag < avg_high_vs_tiny_thr)

    # Decision for averaging
    avg_keep <- both_present & !opp_sign_gap &
      ( keep_strong | (!big_gap_any & !high_vs_tiny) )

    # final averages (unweighted & "weighted" variant)
    avg_z_filt <- ifelse(avg_keep, (z1 + z2) / 2, NA_real_)

    w1 <- TE_zscore_spec_tis_w_filt[[ rep_cols_f[1] ]]
    w2 <- TE_zscore_spec_tis_w_filt[[ rep_cols_f[2] ]]
    avg_w_filt <- ifelse(avg_keep, (w1 + w2) / 2, NA_real_)

    TE_zscore_avg_tab_filt[ , (spec_tis) := avg_z_filt ]
    TE_zscore_weighted_avg_tab_filt[ , (spec_tis) := avg_w_filt ]
  } else {
    TE_zscore_avg_tab_filt[ , (spec_tis) := NA_real_ ]
    TE_zscore_weighted_avg_tab_filt[ , (spec_tis) := NA_real_ ]
  }

  ### ---- Pairwise replicate flags (n = 2) + sample summary ----
  rep_cols_f2 <- setdiff(names(TE_zscore_spec_tis_filt), "feature")
  ratio_cols  <- setdiff(names(TE_ratio_spec_tis), "feature")
  big_cols    <- setdiff(names(TE_bigshoulder_spec_tis), "feature")

  if (length(rep_cols_f2) == 2) {
    z1 <- TE_zscore_spec_tis_filt[[ rep_cols_f2[1] ]]
    z2 <- TE_zscore_spec_tis_filt[[ rep_cols_f2[2] ]]
    r1 <- TE_ratio_spec_tis[[      ratio_cols[1] ]]
    r2 <- TE_ratio_spec_tis[[      ratio_cols[2] ]]
    bs1 <- TE_bigshoulder_spec_tis[[ big_cols[1] ]]
    bs2 <- TE_bigshoulder_spec_tis[[ big_cols[2] ]]

    # -------- Averaging (recomputed here to expose reasons) --------
    both_present <- !(is.na(z1) | is.na(z2))
    same_sign    <- sign(z1) == sign(z2)
    opp_sign_gap <- both_present & (sign(z1) != sign(z2)) & (abs(z1 - z2) > avg_opp_sign_gap)

    minmag <- pmin(abs(z1), abs(z2))
    maxmag <- pmax(abs(z1), abs(z2))

    keep_strong <- both_present & same_sign & (minmag >= avg_hi_keep_min)

    ratio_applicable <- both_present &
      !((abs(z1) >= avg_hi_keep_min) & (abs(z2) >= avg_hi_keep_min)) &
      !((abs(z1) < avg_ratio_skip_below) & (abs(z2) < avg_ratio_skip_below))
    zero_big_gap  <- ratio_applicable & (minmag == 0) & (maxmag > 0)
    ratio_big_gap <- ratio_applicable & (minmag > 0) & ((maxmag / minmag) >= avg_ratio_order_thr)
    big_gap_any   <- zero_big_gap | ratio_big_gap

    high_vs_tiny <- both_present & (maxmag >= avg_hi_keep_min) & (minmag < avg_high_vs_tiny_thr)

    avg_keep_vec <- both_present & !opp_sign_gap &
      ( keep_strong | (!big_gap_any & !high_vs_tiny) )

    z_avg_vec <- ifelse(avg_keep_vec, (z1 + z2) / 2, NA_real_)

    # flags explaining NA averages
    AvgOppSignGap_vec  <- !avg_keep_vec & opp_sign_gap
    AvgBigRatioGap_vec <- !avg_keep_vec & !opp_sign_gap & big_gap_any & !keep_strong
    AvgHighVsTiny_vec  <- !avg_keep_vec & !opp_sign_gap & !big_gap_any & high_vs_tiny

    # -------- QC flags --------
    n_pass_vec <- rowSums(!is.na(cbind(z1, z2)))
    WeakRepro_vec <- n_pass_vec < 2

    both_small    <- (pmax(abs(z1), abs(z2)) < z_small_ignore)
    sign_mismatch <- (abs(z1) >= z_sign_min) & (abs(z2) >= z_sign_min) & (sign(z1) != sign(z2))
    diff_gap      <- abs(z1 - z2)
    rel_gap       <- delta_z_rel_frac * pmax(abs(z1), abs(z2))
    diff_mismatch <- (pmax(abs(z1), abs(z2)) >= z_diff_min_mag) & (diff_gap >= pmax(delta_z_abs, rel_gap))
    RepDiscordant_vec <- (n_pass_vec == 2) & !both_small & (sign_mismatch | diff_mismatch)

    # Require non-trivial shape to compare
    active_shape <- (pmax(r1, r2, na.rm = TRUE) >= 0.20)
    RepShapeMismatch_vec <- (n_pass_vec == 2) & active_shape & (
      xor(isTRUE(bs1), isTRUE(bs2)) | (abs(r1 - r2) >= rep_ratio_delta_thr)
    )

    # Full table for debugging (not written; we write slim below)
    rep_flags_out_full <- data.table(
      feature            = TE_list_tab$V1,
      z_rep1             = z1,
      z_rep2             = z2,
      z_avg              = z_avg_vec,
      ratio_rep1         = r1,
      ratio_rep2         = r2,
      BigShoulder10_rep1 = bs1,
      BigShoulder10_rep2 = bs2,
      n_pass             = n_pass_vec,
      WeakRepro          = WeakRepro_vec,
      RepDiscordant      = RepDiscordant_vec,
      RepShapeMismatch   = RepShapeMismatch_vec
    )

    # Pull per-rep collapsed flags + PASS + fail_reason from diag files
    libs <- spec_tis_meta$Library
    reps <- spec_tis_meta$Replicate
    rep_label1 <- paste0(spec_tis, "_", reps[1], "_", libs[1])
    rep_label2 <- paste0(spec_tis, "_", reps[2], "_", libs[2])

    diag1 <- fread(file.path(out_TE_qc_diagnostics_dir, paste0(rep_label1, "_TE_zscore_v3_postfilter_diag.txt")))[
      , .(feature, rep1_flags = flags, rep1_PASS_post = PASS_post, rep1_fail_reason = fail_reason)]
    diag2 <- fread(file.path(out_TE_qc_diagnostics_dir, paste0(rep_label2, "_TE_zscore_v3_postfilter_diag.txt")))[
      , .(feature, rep2_flags = flags, rep2_PASS_post = PASS_post, rep2_fail_reason = fail_reason)]

    rep_flags_out_full <- merge(rep_flags_out_full, diag1, by="feature", all.x=TRUE, sort=FALSE)
    rep_flags_out_full <- merge(rep_flags_out_full, diag2, by="feature", all.x=TRUE, sort=FALSE)

    # Cross flags string (include reasons average became NA)
    rep_flags_out_full[, cross_flags := {
      a <- ifelse(n_pass == 1, "OnePassOnly", NA_character_)
      b <- ifelse(RepDiscordant, "RepDiscordant", NA_character_)
      c <- ifelse(RepShapeMismatch, "RepShapeMismatch", NA_character_)
      d <- ifelse(AvgOppSignGap_vec,  "AvgOppSignGap",  NA_character_)
      e <- ifelse(AvgBigRatioGap_vec, "AvgBigRatioGap", NA_character_)
      f <- ifelse(AvgHighVsTiny_vec,  "AvgHighVsTiny",  NA_character_)
      s <- ifelse(!is.na(a), a, "")
      s <- ifelse(!is.na(b), ifelse(s=="", b, paste(s,b,sep=";")), s)
      s <- ifelse(!is.na(c), ifelse(s=="", c, paste(s,c,sep=";")), s)
      s <- ifelse(!is.na(d), ifelse(s=="", d, paste(s,d,sep=";")), s)
      s <- ifelse(!is.na(e), ifelse(s=="", e, paste(s,e,sep=";")), s)
      s <- ifelse(!is.na(f), ifelse(s=="", f, paste(s,f,sep=";")), s)
      s[s==""] <- NA_character_
      s
    }]

    # NA reasons per rep
    rep_flags_out_full[, rep1_na_reason := fifelse(is.na(z_rep1),
                                                   fifelse(!is.na(rep1_fail_reason) & rep1_PASS_post==FALSE, rep1_fail_reason, "z_missing"),
                                                   NA_character_)]
    rep_flags_out_full[, rep2_na_reason := fifelse(is.na(z_rep2),
                                                   fifelse(!is.na(rep2_fail_reason) & rep2_PASS_post==FALSE, rep2_fail_reason, "z_missing"),
                                                   NA_character_)]

    # ---- Slim file: feature z_rep1 z_rep2 z_avg rep1_flags rep2_flags cross_flags rep1_na_reason rep2_na_reason ----
    rep_flags_slim <- rep_flags_out_full[, .(feature, z_rep1, z_rep2, z_avg,
                                             rep1_flags, rep2_flags, cross_flags,
                                             rep1_na_reason, rep2_na_reason)]
    rep_flags_slim[, ord := match(feature, TE_order_vec)]
    setorder(rep_flags_slim, ord)
    rep_flags_slim[, ord := NULL]
    rep_flags_slim[, `:=`(z_rep1 = fmt_fixed(z_rep1, 6),
                          z_rep2 = fmt_fixed(z_rep2, 6),
                          z_avg  = fmt_fixed(z_avg,  6))]

    fw(rep_flags_slim, file.path(out_TE_qc_diagnostics_dir, paste0(spec_tis, "_rep_flags_v3.txt")))

    # ---------- Per-sample replicate summary ----------
    both_mask <- (rep_flags_out_full$n_pass == 2)
    n_both_pass   <- sum(both_mask, na.rm = TRUE)
    n_repdiscord  <- sum(rep_flags_out_full$RepDiscordant & both_mask, na.rm = TRUE)
    n_repshape    <- sum(rep_flags_out_full$RepShapeMismatch & both_mask, na.rm = TRUE)
    rate_repdiscord <- if (n_both_pass > 0) n_repdiscord / n_both_pass else NA_real_
    rate_repshape   <- if (n_both_pass > 0) n_repshape   / n_both_pass else NA_real_
    sign_agree_rate <- if (n_both_pass > 0) {
      s1 <- sign(rep_flags_out_full$z_rep1[both_mask])
      s2 <- sign(rep_flags_out_full$z_rep2[both_mask])
      mean(s1 == s2, na.rm = TRUE)
    } else NA_real_
    cor_z <- if (n_both_pass >= 3) {
      suppressWarnings(cor(rep_flags_out_full$z_rep1[both_mask],
                           rep_flags_out_full$z_rep2[both_mask],
                           use = "complete.obs"))
    } else NA_real_

    SampleReplicateDisagree <- (is.finite(rate_repdiscord) && rate_repdiscord >= discordant_rate_thresh) ||
      (is.finite(rate_repshape)   && rate_repshape   >= shape_mismatch_rate_thresh) ||
      (is.finite(cor_z)           && cor_z <  min_rep_cor)

    replicate_qc_summary_tab <- rbind(
      replicate_qc_summary_tab,
      data.table(
        Species_Tissue          = spec_tis,
        n_both_pass             = n_both_pass,
        rate_RepDiscordant      = rate_repdiscord,
        rate_RepShapeMismatch   = rate_repshape,
        sign_agree_rate         = sign_agree_rate,
        cor_z_between_reps      = cor_z,
        SampleReplicateDisagree = SampleReplicateDisagree
      ),
      fill = TRUE
    )
  } # end pairwise
} # end species_tissue

### ---- WRITE OUTPUTS (averages included) ----
# Unfiltered
fw(TE_zscore_reps_tab,                  file.path(tables_dir, out_TE_zscore_reps_file))
fw(TE_zscore_weighted_reps_tab,         file.path(tables_dir, out_TE_weighted_zscore_reps_file))
fw(TE_zscore_avg_tab,                   file.path(tables_dir, out_TE_zscore_avg_file))
fw(TE_zscore_weighted_avg_tab,          file.path(tables_dir, out_TE_weighted_zscore_avg_file))

# Filtered
fw(TE_zscore_reps_tab_filt,             file.path(tables_dir, out_TE_zscore_reps_filt_file))
fw(TE_zscore_weighted_reps_tab_filt,    file.path(tables_dir, out_TE_weighted_zscore_reps_filt_file))
fw(TE_zscore_avg_tab_filt,              file.path(tables_dir, out_TE_zscore_avg_filt_file))
fw(TE_zscore_weighted_avg_tab_filt,     file.path(tables_dir, out_TE_weighted_zscore_avg_filt_file))
# Global averages per Species_Tissue
fw(global_zscore_avgs_tab, file.path(tables_dir, out_global_zscores_avg_file))

# Sample-level replicate QC summary (in size_distr QC folder)
fw(replicate_qc_summary_tab,
   file.path(out_TE_qc_diagnostics_dir, "replicate_qc_summary_v3.txt"))

suppressPackageStartupMessages({ library(data.table) })
setDTthreads(18)

qc_dir <- "../processed/subcounts/size_distr/postfilter_qc_v3"  # adjust if you changed it
diag_files <- list.files(qc_dir, pattern = "_TE_zscore_v3_postfilter_diag.txt$", full.names = TRUE)
stopifnot(length(diag_files) > 0)

summ_list <- lapply(diag_files, function(p) {
  # repli_lib looks like: <spec>_<tis>_<rep>_<lib>
  nm <- sub("_TE_zscore_v3_postfilter_diag.txt$", "", basename(p))
  dt <- fread(p)
  # robust logicals
  for (cc in c("OffsetSuspect")) if (!cc %in% names(dt)) dt[[cc]] <- FALSE

  dt[, repli_lib := nm]
  dt[, Species_Tissue := sub("^((..._...))_.*$", "\\1", nm)]  # expects e.g. nas_ova_1_LIBID

  # classify which neighbor dominates
  dt[, dom := fifelse(shift_9 > shift_11, 9L, 11L)]
  data.table(
    repli_lib = nm,
    Species_Tissue = unique(dt$Species_Tissue),
    n_TE = nrow(dt),
    n_flag = sum(dt$OffsetSuspect, na.rm = TRUE),
    frac_flag = mean(dt$OffsetSuspect, na.rm = TRUE),
    n_dom9 = sum(dt$OffsetSuspect & dt$shift_9 > dt$shift_11, na.rm = TRUE),
    n_dom11 = sum(dt$OffsetSuspect & dt$shift_11 > dt$shift_9, na.rm = TRUE),
    med_ratio_neighbor_flagged = median(dt$ratio_neighbor[dt$OffsetSuspect], na.rm = TRUE)
  )
})

summ <- rbindlist(summ_list, use.names = TRUE, fill = TRUE)
fwrite(summ, file.path(qc_dir, "OffsetSuspect_summary_by_replicate.txt"), sep="\t")

# Top offenders per replicate (helps pick families to inspect)
top_list <- rbindlist(lapply(diag_files, function(p) {
  nm <- sub("_TE_zscore_v3_postfilter_diag.txt$", "", basename(p))
  dt <- fread(p)
  dt[OffsetSuspect == TRUE][order(-ratio_neighbor)][
    1:25, .(feature, ratio_neighbor, shift_9, shift_10, shift_11)][
      , repli_lib := nm]
}), use.names=TRUE, fill=TRUE)
fwrite(top_list, file.path(qc_dir, "OffsetSuspect_top25_per_replicate.txt"), sep="\t")
