# Figures S13 and S14 (and Tables S1/S2): linear models of TE expression (TPM/copy) on H3K9me3 enrichment and
# piRNA abundance (CPM/copy), all 318 TEs, per species and tissue
#   S13A: partial effect of total piRNA CPM/copy (TPM ~ enrich + CPM)          -> plots/FigureS13_piRNA_total_partial_effect.pdf
#   S13B: partial effect of H3K9me3 enrichment (TPM ~ enrich + CPM)           -> plots/FigureS13_H3K9me3_partial_effect.pdf
#   S14A: partial effect of antisense piRNA (TPM ~ enrich + CPM_plus * CPM_minus) -> plots/FigureS14_piRNA_antisense_partial_effect.pdf
#   S14B: partial effect of sense piRNA (same model)                          -> plots/FigureS14_piRNA_sense_partial_effect.pdf
# Model summaries, ANOVAs and Tables S1/S2 are written to reference/tables/TE_multiregress/.
# Organized from: raw/scripts/make_plot/TE_multiregress.R (paths updated; repeated code moved into helper functions; models and outputs unchanged)
# Inputs (reference/tables/):
#   TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt, TE_piRNA_CPM_{plus,minus}_strand_gcov_norm_avgs_miRNA_norm.txt  (small-rna-seq/scripts/10)
#   nasuta_group_all_TE_chip_enrich_avg.txt                                                                  (chip-seq/scripts/08)
#   nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt                                (rna-seq/scripts/04)
# plus strand = sense (same strand as the TE), minus strand = antisense. TEs with a missing value are dropped by lm().
# --- Libraries ---
library(data.table)
library(ggplot2)
library(patchwork)
library(visreg)
library(broom)

### Directories ###
tables_dir     <- "../../reference/tables/"
out_plots_dir  <- "../../plots/"
out_summary_dir<- "../../reference/tables/TE_multiregress/"

# Ensure output dirs exist
dir.create(out_plots_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_summary_dir, showWarnings = FALSE, recursive = TRUE)

### File names ###
chip_enrich_file     <- "nasuta_group_all_TE_chip_enrich_avg.txt"
TPM_file             <- "nasuta_group_TE_TPM_avg_all_TE_len_adj_star_feacou_gene_sum_gcov_norm.txt"
sRNA_CPM_file        <- "TE_piRNA_CPM_gcov_norm_avgs_miRNA_norm.txt"
sRNA_CPM_plus_file   <- "TE_piRNA_CPM_plus_strand_gcov_norm_avgs_miRNA_norm.txt"
sRNA_CPM_minus_file  <- "TE_piRNA_CPM_minus_strand_gcov_norm_avgs_miRNA_norm.txt"

# --- Output filenames ---
out_enrich_visreg     <- "FigureS13_H3K9me3_partial_effect.pdf"
out_CPMtotal_visreg   <- "FigureS13_piRNA_total_partial_effect.pdf"
out_CPMplus_visreg    <- "FigureS14_piRNA_sense_partial_effect.pdf"
out_CPMminus_visreg   <- "FigureS14_piRNA_antisense_partial_effect.pdf"

### Open files ###
sRNA_CPM_table       <- fread(file = paste0(tables_dir, sRNA_CPM_file))
TPM_table            <- fread(file = paste0(tables_dir, TPM_file))
chip_enrich_table    <- fread(file = paste0(tables_dir, chip_enrich_file))
sRNA_CPM_plus_table  <- fread(file = paste0(tables_dir, sRNA_CPM_plus_file))
sRNA_CPM_minus_table <- fread(file = paste0(tables_dir, sRNA_CPM_minus_file))

### Define variables ###
species      <- c("alb", "nas", "kep", "sul", "pal")

# Collect partial effect plots (for 4 panels)
enrich_visreg_all   <- list()
CPMtotal_visreg_all <- list()
CPMplus_visreg_all  <- list()
CPMminus_visreg_all <- list()

# Collectors for tidy outputs
coefs_all  <- list()
glance_all <- list()
anova_all  <- list()

# Helpers
add_id <- function(df, lab, spec, tissue) {
  df$model_block <- lab
  df$species <- spec
  df$tissue <- tissue
  df
}

get_partial_r2 <- function(full_model, term_label) {
  y <- as.character(formula(full_model)[[2]])
  terms <- attr(terms(full_model), "term.labels")
  keep <- setdiff(terms, term_label)
  red <- lm(reformulate(keep, response=y), data = full_model$model)
  SSE_full <- deviance(full_model); SSE_red <- deviance(red)
  (SSE_red - SSE_full) / SSE_red
}

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 2.2e-16) return("< 2.2e-16")
  format(p, scientific = TRUE, digits = 3)
}

# slope, SE and p-value of one term, for the panel annotations
get_term_stats <- function(m, term) {
  cf <- summary(m)$coefficients
  list(
    slope = signif(cf[term, "Estimate"], 3),
    se    = signif(cf[term, "Std. Error"], 2),
    p     = fmt_p(cf[term, "Pr(>|t|)"])
  )
}

# one species/tissue: TPM/copy, H3K9me3 enrichment, total / sense (plus) / antisense (minus) piRNA CPM/copy
tissue_table <- function(spec, tis, tissue_label) {
  spec_tis <- paste0(spec, "_", tis)
  data.table(
    TE        = chip_enrich_table[[1]],
    TPM       = TPM_table[[spec_tis]],
    enrich    = chip_enrich_table[[paste0(spec_tis, "_H3K9me3")]],
    CPM       = sRNA_CPM_table[[spec_tis]],
    CPM_plus  = sRNA_CPM_plus_table[[spec_tis]],
    CPM_minus = sRNA_CPM_minus_table[[spec_tis]],
    tissue    = tissue_label,
    species   = spec
  )
}

# Partial R2 of the terms added between two nested models, from anova(m0, m1)
compute_partial_R2_from_anova <- function(aov_cmp) {
  df_tbl <- if (is.data.frame(aov_cmp)) aov_cmp else as.data.frame(aov_cmp)
  if (nrow(df_tbl) < 2) return(NA_real_)
  rss_red  <- suppressWarnings(df_tbl$RSS[1])
  rss_full <- suppressWarnings(df_tbl$RSS[2])
  if (is.na(rss_red) || is.na(rss_full) || rss_red <= 0) return(NA_real_)
  (rss_red - rss_full) / rss_red
}

# One row of a model-comparison table (Tables S1/S2) from anova(m0, m1)
extract_row <- function(cmp, label, sp, tis, nte) {
  df_tbl <- as.data.frame(cmp)
  if (nrow(df_tbl) < 2) {
    return(data.frame(
      Species = sp, Tissue = tis, N_TEs = nte, Comparison = label,
      Delta_DF = NA_real_, F = NA_real_, p_value = NA_real_,
      PartialR2_added = NA_real_, stringsAsFactors = FALSE
    ))
  }
  data.frame(
    Species = sp,
    Tissue  = tis,
    N_TEs   = nte,
    Comparison      = label,
    Delta_DF        = as.numeric(suppressWarnings(df_tbl$Df[2])),
    F               = as.numeric(suppressWarnings(df_tbl$F[2])),
    p_value         = as.numeric(suppressWarnings(df_tbl$`Pr(>F)`[2])),
    PartialR2_added = round(compute_partial_R2_from_anova(df_tbl), 4),
    stringsAsFactors = FALSE
  )
}

# ---- CONSISTENT AXES for CPM+ and CPM− across species ----
cpm_plus_xlim  <- c(-5, 15)
cpm_minus_xlim <- c(-5, 15)
cpm_pm_ylim    <- c(-15, 5)   # shared y-range for CPM+ and CPM− panels

# =========================
# MAIN LOOP
# =========================
for (i in seq_along(species)) {
  spec <- species[i]
  message("Processing: ", spec)
  table_compare_ova <- tissue_table(spec, "ova", "ovaries")
  table_compare_tes <- tissue_table(spec, "tes", "testes")

  ### Combined data ###
  combined_data <- rbind(table_compare_ova, table_compare_tes)
  combined_data$tissue <- factor(combined_data$tissue, levels = c("ovaries","testes"))
  
  # ----------------------------------
  # A) TPM MODELS (per tissue)
  # ----------------------------------
  ## OVARIES
  ova_unstr      <- lm(TPM ~ enrich + CPM, data = table_compare_ova)
  ova_cpm_only   <- lm(TPM ~ CPM,          data = table_compare_ova)
  ova_enr_only   <- lm(TPM ~ enrich,       data = table_compare_ova)
  ova_str_add    <- lm(TPM ~ enrich + CPM_plus + CPM_minus,         data = table_compare_ova)
  ova_str_int    <- lm(TPM ~ enrich + CPM_plus * CPM_minus,         data = table_compare_ova)
  ova_str_only   <- lm(TPM ~ CPM_plus + CPM_minus,                  data = table_compare_ova)
  
  # Partial ANOVAs (unstranded)
  ova_add_enrich_beyond_CPM <- anova(ova_cpm_only, ova_unstr)
  ova_add_CPM_beyond_enrich <- anova(ova_enr_only, ova_unstr)
  
  # Partial ANOVAs (stranded additive)
  ova_add_enrich_beyond_strand <- anova(ova_str_only, ova_str_add)
  ova_add_strand_beyond_enrich <- anova(ova_enr_only, ova_str_add)
  
  # Structure comparisons
  ova_unstr_vs_str_add   <- anova(ova_unstr, ova_str_add)
  ova_str_add_vs_str_int <- anova(ova_str_add, ova_str_int)
  ova_unstr_vs_str_int   <- anova(ova_unstr, ova_str_int)
  
  ## TESTES
  tes_unstr      <- lm(TPM ~ enrich + CPM, data = table_compare_tes)
  tes_cpm_only   <- lm(TPM ~ CPM,          data = table_compare_tes)
  tes_enr_only   <- lm(TPM ~ enrich,       data = table_compare_tes)
  tes_str_add    <- lm(TPM ~ enrich + CPM_plus + CPM_minus,         data = table_compare_tes)
  tes_str_int    <- lm(TPM ~ enrich + CPM_plus * CPM_minus,         data = table_compare_tes)
  tes_str_only   <- lm(TPM ~ CPM_plus + CPM_minus,                  data = table_compare_tes)
  
  tes_add_enrich_beyond_CPM <- anova(tes_cpm_only, tes_unstr)
  tes_add_CPM_beyond_enrich <- anova(tes_enr_only, tes_unstr)
  
  tes_add_enrich_beyond_strand <- anova(tes_str_only, tes_str_add)
  tes_add_strand_beyond_enrich <- anova(tes_enr_only, tes_str_add)
  
  tes_unstr_vs_str_add   <- anova(tes_unstr, tes_str_add)
  tes_str_add_vs_str_int <- anova(tes_str_add, tes_str_int)
  tes_unstr_vs_str_int   <- anova(tes_unstr, tes_str_int)
  
  # ----------------------------------
  # B) ENRICHMENT MODELS (per tissue)
  # ----------------------------------
  ## OVARIES
  ova_enr_unstr <- lm(enrich ~ CPM, data = table_compare_ova)
  ova_enr_str   <- lm(enrich ~ CPM_plus + CPM_minus, data = table_compare_ova)
  ova_enr_minus_only <- lm(enrich ~ CPM_minus, data = table_compare_ova)
  ova_enr_plus_only  <- lm(enrich ~ CPM_plus,  data = table_compare_ova)
  ova_enr_add_plus_beyond_minus <- anova(ova_enr_minus_only, ova_enr_str)
  ova_enr_add_minus_beyond_plus <- anova(ova_enr_plus_only,  ova_enr_str)
  
  ## TESTES
  tes_enr_unstr <- lm(enrich ~ CPM, data = table_compare_tes)
  tes_enr_str   <- lm(enrich ~ CPM_plus + CPM_minus, data = table_compare_tes)
  tes_enr_minus_only <- lm(enrich ~ CPM_minus, data = table_compare_tes)
  tes_enr_plus_only  <- lm(enrich ~ CPM_plus,  data = table_compare_tes)
  tes_enr_add_plus_beyond_minus <- anova(tes_enr_minus_only, tes_enr_str)
  tes_enr_add_minus_beyond_plus <- anova(tes_enr_plus_only,  tes_enr_str)
  
  # ----------------------------------
  # C) COMBINED (ovaries + testes; shared slopes)
  # ----------------------------------
  comb_unstr_TPM     <- lm(TPM ~ enrich + CPM + tissue,                   data = combined_data)
  comb_str_add_TPM   <- lm(TPM ~ enrich + CPM_plus + CPM_minus + tissue,  data = combined_data)
  comb_str_int_TPM   <- lm(TPM ~ enrich + CPM_plus * CPM_minus + tissue,  data = combined_data)
  
  comb_unstr_vs_str_add_TPM   <- anova(comb_unstr_TPM, comb_str_add_TPM)
  comb_str_add_vs_str_int_TPM <- anova(comb_str_add_TPM, comb_str_int_TPM)
  comb_unstr_vs_str_int_TPM   <- anova(comb_unstr_TPM, comb_str_int_TPM)
  
  comb_enr_unstr <- lm(enrich ~ CPM + tissue, data = combined_data)
  comb_enr_str   <- lm(enrich ~ CPM_plus + CPM_minus + tissue, data = combined_data)
  
  # ----------------------------------
  # D) PARTIAL EFFECT PLOTS
  #    1) Unstranded: enrich & total CPM
  #    2) Stranded interaction: CPM_plus & CPM_minus (with slope±SE and p annotations)
  # ----------------------------------
  
  # ------- stats for enrich panel annotations (from unstranded TPM models) -------
  ova_enrich_stats <- get_term_stats(ova_unstr, "enrich")
  tes_enrich_stats <- get_term_stats(tes_unstr, "enrich")
  
  ova_enrich_slope   <- ova_enrich_stats$slope
  ova_enrich_std     <- ova_enrich_stats$se
  ova_enrich_pvalue  <- ova_enrich_stats$p
  
  tes_enrich_slope   <- tes_enrich_stats$slope
  tes_enrich_std     <- tes_enrich_stats$se
  tes_enrich_pvalue  <- tes_enrich_stats$p
  # ------------------------------------------------------------------------------ 
  
  # --- (1) Unstranded partials: enrich and total CPM ---
  ova_vis_enrich <- visreg(ova_unstr, "enrich", plot = FALSE)
  ova_enrich_dt  <- as.data.table(ova_vis_enrich$fit)[, `:=`(tissue="ovaries", predictor="enrich")]
  
  ova_vis_CPM <- visreg(ova_unstr, "CPM", plot = FALSE)
  ova_CPM_dt  <- as.data.table(ova_vis_CPM$fit)[, `:=`(tissue="ovaries", predictor="CPM")]
  
  tes_vis_enrich <- visreg(tes_unstr, "enrich", plot = FALSE)
  tes_enrich_dt  <- as.data.table(tes_vis_enrich$fit)[, `:=`(tissue="testes", predictor="enrich")]
  
  tes_vis_CPM <- visreg(tes_unstr, "CPM", plot = FALSE)
  tes_CPM_dt  <- as.data.table(tes_vis_CPM$fit)[, `:=`(tissue="testes", predictor="CPM")]
  
  visreg_all <- rbindlist(list(ova_enrich_dt, tes_enrich_dt, ova_CPM_dt, tes_CPM_dt))
  visreg_all[predictor == "enrich", predictor := "H3K9me3 enrichment"]
  visreg_all[predictor == "CPM",    predictor := "piRNA abundance"]
  
  visreg_enrich <- visreg_all[predictor == "H3K9me3 enrichment"]
  visreg_CPMtot <- visreg_all[predictor == "piRNA abundance"]
  
  enrich_visreg <- ggplot(visreg_enrich, aes(x = enrich, y = visregFit, color = tissue)) +
    geom_ribbon(aes(ymin = visregLwr, ymax = visregUpr, fill = tissue), alpha = 0.4, color = NA) +
    geom_line() +
    scale_color_manual(name = NULL, values = c("ovaries" = "red", "testes" = "blue")) +
    scale_fill_manual(name = NULL, values = c("ovaries" = "pink", "testes" = "lightblue")) +
    labs(x = "H3K9me3 enrichment (log2 ChIP/input)", y = "Adjusted TE expression (log2 TPM)") +
    xlim(c(-2,6)) + ylim(c(-15, 5)) +
    annotate("text", x = -2, y = -12.75, hjust = 0, label = paste0(
      "Ovaries: slope = ", ova_enrich_slope," \u00B1 ", ova_enrich_std, ", p = ", ova_enrich_pvalue), size = 4) +
    annotate("text", x = -2, y = -14, hjust = 0, label = paste0(
      "Testes: slope = ", tes_enrich_slope, " \u00B1 ", tes_enrich_std, ", p = ", tes_enrich_pvalue), size = 4) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text  = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 16))
  enrich_visreg_all[[i]] <- enrich_visreg
  
  # ------- stats for CPM panel annotations (from unstranded TPM models) -------
  ova_CPM_stats <- get_term_stats(ova_unstr, "CPM")
  tes_CPM_stats <- get_term_stats(tes_unstr, "CPM")
  
  ova_CPM_slope  <- ova_CPM_stats$slope
  ova_CPM_std    <- ova_CPM_stats$se
  ova_CPM_pvalue <- ova_CPM_stats$p
  
  tes_CPM_slope  <- tes_CPM_stats$slope
  tes_CPM_std    <- tes_CPM_stats$se
  tes_CPM_pvalue <- tes_CPM_stats$p
  # ---------------------------------------------------------------------------
  
  
  CPMtotal_visreg <- ggplot(visreg_CPMtot, aes(x = CPM, y = visregFit, color = tissue)) +
    geom_ribbon(aes(ymin = visregLwr, ymax = visregUpr, fill = tissue), alpha = 0.4, color = NA) +
    geom_line() +
    scale_color_manual(name = NULL, values = c("ovaries" = "red", "testes" = "blue")) +
    scale_fill_manual(name = NULL, values = c("ovaries" = "pink", "testes" = "lightblue")) +
    xlim(c(-15, 15)) + ylim(c(-20, 0)) +
    labs(x = "piRNA on TEs (log2 CPM)", y = "Adjusted TE expression (log2 TPM)") +
    # bottom-of-panel annotations (consistent placement)
    annotate("text", x = 15, y = -18.5, hjust = 1,
             label = paste0("Ovaries: slope = ", ova_CPM_slope, " \u00B1 ", ova_CPM_std,
                            ", p = ", ova_CPM_pvalue),
             size = 4) +
    annotate("text", x = 15, y = -19.5, hjust = 1,
             label = paste0("Testes:  slope = ", tes_CPM_slope, " \u00B1 ", tes_CPM_std,
                            ", p = ", tes_CPM_pvalue),
             size = 4) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text  = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 16))
  CPMtotal_visreg_all[[i]] <- CPMtotal_visreg
  
  # --- (2) Stranded interaction partials: CPM_plus & CPM_minus with annotations ---
  coef_ova <- summary(ova_str_int)$coefficients
  coef_tes <- summary(tes_str_int)$coefficients
  
  ova_plus_est  <- signif(coef_ova["CPM_plus",  "Estimate"], 3)
  ova_plus_se   <- signif(coef_ova["CPM_plus",  "Std. Error"], 2)
  ova_plus_p    <- fmt_p(coef_ova["CPM_plus",  "Pr(>|t|)"])
  
  ova_minus_est <- signif(coef_ova["CPM_minus", "Estimate"], 3)
  ova_minus_se  <- signif(coef_ova["CPM_minus", "Std. Error"], 2)
  ova_minus_p   <- fmt_p(coef_ova["CPM_minus", "Pr(>|t|)"])
  
  tes_plus_est  <- signif(coef_tes["CPM_plus",  "Estimate"], 3)
  tes_plus_se   <- signif(coef_tes["CPM_plus",  "Std. Error"], 2)
  tes_plus_p    <- fmt_p(coef_tes["CPM_plus",  "Pr(>|t|)"])
  
  tes_minus_est <- signif(coef_tes["CPM_minus", "Estimate"], 3)
  tes_minus_se  <- signif(coef_tes["CPM_minus", "Std. Error"], 2)
  tes_minus_p   <- fmt_p(coef_tes["CPM_minus", "Pr(>|t|)"])
  
  # CPM_plus partials (consistent axes + bottom-left annotations)
  ova_vis_plus <- visreg(ova_str_int, "CPM_plus", plot = FALSE)
  ova_plus_dt  <- as.data.table(ova_vis_plus$fit)[, `:=`(tissue="ovaries", predictor="CPM_plus")]
  tes_vis_plus <- visreg(tes_str_int, "CPM_plus", plot = FALSE)
  tes_plus_dt  <- as.data.table(tes_vis_plus$fit)[, `:=`(tissue="testes",  predictor="CPM_plus")]
  visreg_plus  <- rbindlist(list(ova_plus_dt, tes_plus_dt))
  
  x_ann_plus <- cpm_plus_xlim[1] + 0.05 * diff(cpm_plus_xlim)
  y_ann1     <- cpm_pm_ylim[1] + 2.0
  y_ann2     <- cpm_pm_ylim[1] + 0.9
  
  CPMplus_visreg <- ggplot(visreg_plus, aes(x = CPM_plus, y = visregFit, color = tissue)) +
    geom_ribbon(aes(ymin = visregLwr, ymax = visregUpr, fill = tissue), alpha = 0.4, color = NA) +
    geom_line() +
    scale_color_manual(name = NULL, values = c("ovaries" = "red", "testes" = "blue")) +
    scale_fill_manual(name = NULL, values = c("ovaries" = "pink", "testes" = "lightblue")) +
    labs(x = "sense piRNA on TEs (log2 CPM)", y = "Adjusted TE expression (log2 TPM)") +
    xlim(cpm_plus_xlim) + ylim(cpm_pm_ylim) +
    annotate("text", x = x_ann_plus, y = y_ann1, hjust = 0,
             label = paste0("Ovaries: slope = ", ova_plus_est, " \u00B1 ", ova_plus_se,
                            ", p = ", ova_plus_p), size = 4) +
    annotate("text", x = x_ann_plus, y = y_ann2, hjust = 0,
             label = paste0("Testes:  slope = ", tes_plus_est, " \u00B1 ", tes_plus_se,
                            ", p = ", tes_plus_p), size = 4) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text  = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 16))
  CPMplus_visreg_all[[i]] <- CPMplus_visreg
  
  # CPM_minus partials (consistent axes + bottom-left annotations)
  ova_vis_minus <- visreg(ova_str_int, "CPM_minus", plot = FALSE)
  ova_minus_dt  <- as.data.table(ova_vis_minus$fit)[, `:=`(tissue="ovaries", predictor="CPM_minus")]
  tes_vis_minus <- visreg(tes_str_int, "CPM_minus", plot = FALSE)
  tes_minus_dt  <- as.data.table(tes_vis_minus$fit)[, `:=`(tissue="testes",  predictor="CPM_minus")]
  visreg_minus  <- rbindlist(list(ova_minus_dt, tes_minus_dt))
  
  x_ann_minus <- cpm_minus_xlim[1] + 0.05 * diff(cpm_minus_xlim)
  y_annm1     <- cpm_pm_ylim[1] + 2.0
  y_annm2     <- cpm_pm_ylim[1] + 0.9
  
  CPMminus_visreg <- ggplot(visreg_minus, aes(x = CPM_minus, y = visregFit, color = tissue)) +
    geom_ribbon(aes(ymin = visregLwr, ymax = visregUpr, fill = tissue), alpha = 0.4, color = NA) +
    geom_line() +
    scale_color_manual(name = NULL, values = c("ovaries" = "red", "testes" = "blue")) +
    scale_fill_manual(name = NULL, values = c("ovaries" = "pink", "testes" = "lightblue")) +
    labs(x = "antisense piRNA on TEs (log2 CPM)", y = "Adjusted TE expression (log2 TPM)") +
    xlim(cpm_minus_xlim) + ylim(cpm_pm_ylim) +
    annotate("text", x = x_ann_minus, y = y_annm1, hjust = 0,
             label = paste0("Ovaries: slope = ", ova_minus_est, " \u00B1 ", ova_minus_se,
                            ", p = ", ova_minus_p), size = 4) +
    annotate("text", x = x_ann_minus, y = y_annm2, hjust = 0,
             label = paste0("Testes:  slope = ", tes_minus_est, " \u00B1 ", tes_minus_se,
                            ", p = ", tes_minus_p), size = 4) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text  = element_text(size = 15),
          legend.position = "right",
          legend.key.size = unit(1, "cm"),
          legend.text = element_text(size = 16))
  CPMminus_visreg_all[[i]] <- CPMminus_visreg
  
  # ----------------------------------
  # E) WRITE PER-SPECIES SUMMARIES
  # ----------------------------------
  model_output_file <- paste0(out_summary_dir, spec, "_ANOVA_and_models.txt")
  sink(model_output_file)
  
  cat("===== ", spec, " OVARIES: TPM =====\n\n", sep = "")
  cat("TPM ~ enrich + CPM\n"); print(summary(ova_unstr)); cat("\n")
  cat("ANOVA: add enrich beyond CPM\n"); print(ova_add_enrich_beyond_CPM); cat("\n")
  cat("ANOVA: add CPM beyond enrich\n"); print(ova_add_CPM_beyond_enrich); cat("\n\n")
  
  cat("TPM ~ enrich + CPM_plus + CPM_minus (additive)\n"); print(summary(ova_str_add)); cat("\n")
  cat("ANOVA: add enrich beyond strands (additive)\n"); print(ova_add_enrich_beyond_strand); cat("\n")
  cat("ANOVA: add strands beyond enrich (additive)\n"); print(ova_add_strand_beyond_enrich); cat("\n")
  cat("ANOVA: UNSTRANDED vs STRANDED ADDITIVE\n"); print(ova_unstr_vs_str_add); cat("\n\n")
  
  cat("TPM ~ enrich + CPM_plus * CPM_minus (interaction)\n"); print(summary(ova_str_int)); cat("\n")
  cat("ANOVA: STRANDED ADDITIVE vs STRANDED INTERACTION (tests interaction)\n"); print(ova_str_add_vs_str_int); cat("\n")
  cat("ANOVA: UNSTRANDED vs STRANDED INTERACTION\n"); print(ova_unstr_vs_str_int); cat("\n\n")
  
  cat("===== ", spec, " TESTES: TPM =====\n\n", sep = "")
  cat("TPM ~ enrich + CPM\n"); print(summary(tes_unstr)); cat("\n")
  cat("ANOVA: add enrich beyond CPM\n"); print(tes_add_enrich_beyond_CPM); cat("\n")
  cat("ANOVA: add CPM beyond enrich\n"); print(tes_add_CPM_beyond_enrich); cat("\n\n")
  
  cat("TPM ~ enrich + CPM_plus + CPM_minus (additive)\n"); print(summary(tes_str_add)); cat("\n")
  cat("ANOVA: add enrich beyond strands (additive)\n"); print(tes_add_enrich_beyond_strand); cat("\n")
  cat("ANOVA: add strands beyond enrich (additive)\n"); print(tes_add_strand_beyond_enrich); cat("\n")
  cat("ANOVA: UNSTRANDED vs STRANDED ADDITIVE\n"); print(tes_unstr_vs_str_add); cat("\n\n")
  
  cat("TPM ~ enrich + CPM_plus * CPM_minus (interaction)\n"); print(summary(tes_str_int)); cat("\n")
  cat("ANOVA: STRANDED ADDITIVE vs STRANDED INTERACTION (tests interaction)\n"); print(tes_str_add_vs_str_int); cat("\n")
  cat("ANOVA: UNSTRANDED vs STRANDED INTERACTION\n"); print(tes_unstr_vs_str_int); cat("\n\n")
  
  cat("===== ", spec, " OVARIES: ENRICH =====\n\n", sep = "")
  cat("enrich ~ CPM\n"); print(summary(ova_enr_unstr)); cat("\n")
  cat("enrich ~ CPM_plus + CPM_minus\n"); print(summary(ova_enr_str)); cat("\n")
  cat("ANOVA (stranded): add CPM_plus beyond CPM_minus\n"); print(ova_enr_add_plus_beyond_minus); cat("\n")
  cat("ANOVA (stranded): add CPM_minus beyond CPM_plus\n"); print(ova_enr_add_minus_beyond_plus); cat("\n\n")
  
  cat("===== ", spec, " TESTES: ENRICH =====\n\n", sep = "")
  cat("enrich ~ CPM\n"); print(summary(tes_enr_unstr)); cat("\n")
  cat("enrich ~ CPM_plus + CPM_minus\n"); print(summary(tes_enr_str)); cat("\n")
  cat("ANOVA (stranded): add CPM_plus beyond CPM_minus\n"); print(tes_enr_add_plus_beyond_minus); cat("\n")
  cat("ANOVA (stranded): add CPM_minus beyond CPM_plus\n"); print(tes_enr_add_minus_beyond_plus); cat("\n\n")
  
  cat("===== ", spec, " COMBINED (ovaries + testes): TPM =====\n\n", sep = "")
  cat("TPM ~ enrich + CPM + tissue\n"); print(summary(comb_unstr_TPM)); cat("\n")
  cat("TPM ~ enrich + CPM_plus + CPM_minus + tissue (additive)\n"); print(summary(comb_str_add_TPM)); cat("\n")
  cat("TPM ~ enrich + CPM_plus * CPM_minus + tissue (interaction)\n"); print(summary(comb_str_int_TPM)); cat("\n")
  cat("ANOVA: UNSTRANDED vs STRANDED ADDITIVE (pooled)\n"); print(comb_unstr_vs_str_add_TPM); cat("\n")
  cat("ANOVA: STRANDED ADDITIVE vs STRANDED INTERACTION (pooled)\n"); print(comb_str_add_vs_str_int_TPM); cat("\n")
  cat("ANOVA: UNSTRANDED vs STRANDED INTERACTION (pooled)\n"); print(comb_unstr_vs_str_int_TPM); cat("\n\n")
  
  cat("===== ", spec, " COMBINED (ovaries + testes): ENRICH =====\n\n", sep = "")
  cat("enrich ~ CPM + tissue\n"); print(summary(comb_enr_unstr)); cat("\n")
  cat("enrich ~ CPM_plus + CPM_minus + tissue\n"); print(summary(comb_enr_str)); cat("\n")
  
  sink()
  
  # --- store tidy outputs
  coefs_all <- c(
    coefs_all,
    list(add_id(broom::tidy(ova_unstr,    conf.int=TRUE), "ova_TPM_unstr",     spec, "ovaries")),
    list(add_id(broom::tidy(ova_str_add,  conf.int=TRUE), "ova_TPM_str_add",   spec, "ovaries")),
    list(add_id(broom::tidy(ova_str_int,  conf.int=TRUE), "ova_TPM_str_int",   spec, "ovaries")),
    list(add_id(broom::tidy(tes_unstr,    conf.int=TRUE), "tes_TPM_unstr",     spec, "testes")),
    list(add_id(broom::tidy(tes_str_add,  conf.int=TRUE), "tes_TPM_str_add",   spec, "testes")),
    list(add_id(broom::tidy(tes_str_int,  conf.int=TRUE), "tes_TPM_str_int",   spec, "testes")),
    list(add_id(broom::tidy(ova_enr_unstr,conf.int=TRUE), "ova_ENR_unstr",     spec, "ovaries")),
    list(add_id(broom::tidy(ova_enr_str,  conf.int=TRUE), "ova_ENR_str",       spec, "ovaries")),
    list(add_id(broom::tidy(tes_enr_unstr,conf.int=TRUE), "tes_ENR_unstr",     spec, "testes")),
    list(add_id(broom::tidy(tes_enr_str,  conf.int=TRUE), "tes_ENR_str",       spec, "testes")),
    list(add_id(broom::tidy(comb_unstr_TPM,conf.int=TRUE),"comb_TPM_unstr",    spec, "both")),
    list(add_id(broom::tidy(comb_str_add_TPM,conf.int=TRUE),"comb_TPM_str_add",spec, "both")),
    list(add_id(broom::tidy(comb_str_int_TPM,conf.int=TRUE),"comb_TPM_str_int",spec, "both")),
    list(add_id(broom::tidy(comb_enr_unstr,conf.int=TRUE),"comb_ENR_unstr",    spec, "both")),
    list(add_id(broom::tidy(comb_enr_str,  conf.int=TRUE),"comb_ENR_str",      spec, "both"))
  )
  
  add_gl <- function(m, lab, spec, tissue) add_id(broom::glance(m), lab, spec, tissue)
  glance_all <- c(
    glance_all,
    list(add_gl(ova_unstr, "ova_TPM_unstr", spec, "ovaries")),
    list(add_gl(ova_str_add, "ova_TPM_str_add", spec, "ovaries")),
    list(add_gl(ova_str_int, "ova_TPM_str_int", spec, "ovaries")),
    list(add_gl(tes_unstr, "tes_TPM_unstr", spec, "testes")),
    list(add_gl(tes_str_add, "tes_TPM_str_add", spec, "testes")),
    list(add_gl(tes_str_int, "tes_TPM_str_int", spec, "testes")),
    list(add_gl(ova_enr_unstr, "ova_ENR_unstr", spec, "ovaries")),
    list(add_gl(ova_enr_str, "ova_ENR_str", spec, "ovaries")),
    list(add_gl(tes_enr_unstr, "tes_ENR_unstr", spec, "testes")),
    list(add_gl(tes_enr_str, "tes_ENR_str", spec, "testes")),
    list(add_gl(comb_unstr_TPM, "comb_TPM_unstr", spec, "both")),
    list(add_gl(comb_str_add_TPM, "comb_TPM_str_add", spec, "both")),
    list(add_gl(comb_str_int_TPM, "comb_TPM_str_int", spec, "both")),
    list(add_gl(comb_enr_unstr, "comb_ENR_unstr", spec, "both")),
    list(add_gl(comb_enr_str, "comb_ENR_str", spec, "both"))
  )
  
  add_an <- function(a, testname, lab, spec, tissue) {
    df <- as.data.frame(a)
    df$test <- testname
    add_id(df, lab, spec, tissue)
  }
  anova_all <- c(
    anova_all,
    # Ovaries TPM
    list(add_an(ova_add_enrich_beyond_CPM,   "add_enrich_beyond_CPM",        "ova_TPM_unstr", spec, "ovaries")),
    list(add_an(ova_add_CPM_beyond_enrich,   "add_CPM_beyond_enrich",        "ova_TPM_unstr", spec, "ovaries")),
    list(add_an(ova_unstr_vs_str_add,        "compare_unstranded_vs_str_add","ova_TPM_compare", spec, "ovaries")),
    list(add_an(ova_str_add_vs_str_int,      "compare_str_add_vs_str_int",   "ovaries_TPM_compare", spec, "ovaries")),
    list(add_an(ova_unstr_vs_str_int,        "compare_unstranded_vs_str_int","ovaries_TPM_compare", spec, "ovaries")),
    list(add_an(ova_add_enrich_beyond_strand,"add_enrich_beyond_strands",    "ova_TPM_str_add", spec, "ovaries")),
    list(add_an(ova_add_strand_beyond_enrich,"add_strands_beyond_enrich",    "ova_TPM_str_add", spec, "ovaries")),
    # Testes TPM
    list(add_an(tes_add_enrich_beyond_CPM,   "add_enrich_beyond_CPM",        "tes_TPM_unstr", spec, "testes")),
    list(add_an(tes_add_CPM_beyond_enrich,   "add_CPM_beyond_enrich",        "tes_TPM_unstr", spec, "testes")),
    list(add_an(tes_unstr_vs_str_add,        "compare_unstranded_vs_str_add","tes_TPM_compare", spec, "testes")),
    list(add_an(tes_str_add_vs_str_int,      "compare_str_add_vs_str_int",   "testes_TPM_compare", spec, "testes")),
    list(add_an(tes_unstr_vs_str_int,        "compare_unstranded_vs_str_int","testes_TPM_compare", spec, "testes")),
    list(add_an(tes_add_enrich_beyond_strand,"add_enrich_beyond_strands",    "tes_TPM_str_add", spec, "testes")),
    list(add_an(tes_add_strand_beyond_enrich,"add_strands_beyond_enrich",    "tes_TPM_str_add", spec, "testes")),
    # Enrichment stranded partials
    list(add_an(ova_enr_add_plus_beyond_minus,  "add_CPM_plus_beyond_CPM_minus","ova_ENR_str", spec, "ovaries")),
    list(add_an(ova_enr_add_minus_beyond_plus,  "add_CPM_minus_beyond_CPM_plus","ova_ENR_str", spec, "ovaries")),
    list(add_an(tes_enr_add_plus_beyond_minus,  "add_CPM_plus_beyond_CPM_minus","tes_ENR_str", spec, "testes")),
    list(add_an(tes_enr_add_minus_beyond_plus,  "add_CPM_minus_beyond_CPM_plus","tes_ENR_str", spec, "testes")),
    # Combined TPM comparisons
    list(add_an(comb_unstr_vs_str_add_TPM,   "compare_unstranded_vs_str_add", "comb_TPM_compare", spec, "both")),
    list(add_an(comb_str_add_vs_str_int_TPM, "compare_str_add_vs_str_int",    "comb_TPM_compare", spec, "both")),
    list(add_an(comb_unstr_vs_str_int_TPM,   "compare_unstranded_vs_str_int", "comb_TPM_compare", spec, "both"))
  )
}

### Final combined partial-effect panels (25 x 5 in)
enrich_visreg_final    <- wrap_plots(plotlist = enrich_visreg_all,   nrow = 1, guides = "collect") & theme(legend.position = "right")
CPMtotal_visreg_final  <- wrap_plots(plotlist = CPMtotal_visreg_all, nrow = 1, guides = "collect") & theme(legend.position = "right")
CPMplus_visreg_final   <- wrap_plots(plotlist = CPMplus_visreg_all,  nrow = 1, guides = "collect") & theme(legend.position = "right")
CPMminus_visreg_final  <- wrap_plots(plotlist = CPMminus_visreg_all, nrow = 1, guides = "collect") & theme(legend.position = "right")

### Save plots
ggsave(paste0(out_plots_dir, out_enrich_visreg), plot = enrich_visreg_final, width = 25, height = 5, units = "in", device = "pdf")
ggsave(paste0(out_plots_dir, out_CPMtotal_visreg), plot = CPMtotal_visreg_final, width = 25, height = 5, units = "in", device = "pdf")
ggsave(paste0(out_plots_dir, out_CPMplus_visreg), plot = CPMplus_visreg_final, width = 25, height = 5, units = "in", device = "pdf")
ggsave(paste0(out_plots_dir, out_CPMminus_visreg), plot = CPMminus_visreg_final, width = 25, height = 5, units = "in", device = "pdf")

### Save tidy TAB-DELIMITED summaries
coefs_df  <- data.table::rbindlist(coefs_all,  fill = TRUE)
glance_df <- data.table::rbindlist(glance_all, fill = TRUE)
anova_df  <- data.table::rbindlist(anova_all,  fill = TRUE)

# BH correction for ANOVA p-values if present
pcol <- intersect(names(anova_df), c("Pr(>F)", "Pr..F."))
if (length(pcol) == 1) {
  anova_df$p_BH <- p.adjust(anova_df[[pcol]], method = "BH")
}

fwrite(coefs_df,  file.path(out_summary_dir, "coefficients_all.tsv"), sep = "\t")
fwrite(glance_df, file.path(out_summary_dir, "model_glance_all.tsv"), sep = "\t")
fwrite(anova_df,  file.path(out_summary_dir, "anova_partial_tests_all.tsv"), sep = "\t")

### =========================
### TABLE (Table3_TEexpr_unstranded.tsv): TE expression ~ enrich + total piRNA, all TEs
### =========================

# Collector list
table1_all <- list()

for (i in seq_along(species)) {
  spec <- species[i]
  message("Summarizing Table 1 for: ", spec)
  
  table_compare_ova <- tissue_table(spec, "ova", "ovaries")
  table_compare_tes <- tissue_table(spec, "tes", "testes")

  for (df in list(table_compare_ova, table_compare_tes)) {
    tis <- unique(df$tissue)
    
    # Fit unstranded model
    fit <- lm(TPM ~ enrich + CPM, data = df)
    smry <- summary(fit)
    
    # Extract coefficients
    coef_df <- broom::tidy(fit)
    
    beta_enrich <- coef_df$estimate[coef_df$term == "enrich"]
    se_enrich   <- coef_df$std.error[coef_df$term == "enrich"]
    p_enrich    <- coef_df$p.value[coef_df$term == "enrich"]
    
    beta_cpm <- coef_df$estimate[coef_df$term == "CPM"]
    se_cpm   <- coef_df$std.error[coef_df$term == "CPM"]
    p_cpm    <- coef_df$p.value[coef_df$term == "CPM"]
    
    # Partial R² for each predictor
    pr2_enrich <- get_partial_r2(fit, "enrich")
    pr2_cpm    <- get_partial_r2(fit, "CPM")
    
    # Overall adj. R²
    adj_r2 <- smry$adj.r.squared
    
    # Number of TEs
    n_te <- nrow(df)
    
    # Store one row
    table1_all[[length(table1_all) + 1]] <- data.frame(
      Species       = spec,
      Tissue        = tis,
      N_TEs         = n_te,
      Adj_R2        = round(adj_r2, 3),
      Beta_H3K9me3  = round(beta_enrich, 3),
      SE_H3K9me3    = round(se_enrich, 3),
      p_H3K9me3     = signif(p_enrich, 3),
      PartialR2_H3K9= round(pr2_enrich, 3),
      Beta_piRNA    = round(beta_cpm, 3),
      SE_piRNA      = round(se_cpm, 3),
      p_piRNA       = signif(p_cpm, 3),
      PartialR2_piRNA = round(pr2_cpm, 3)
    )
  }
}

# Bind all rows
table1_df <- do.call(rbind, table1_all)

# Save TSV
fwrite(table1_df, file.path(out_summary_dir, "Table3_TEexpr_unstranded.tsv"), sep = "\t")

### =========================
### TABLE S1: Model comparisons for TE expression (TPM as response)
###  - Comparisons per species × tissue:
###    (a) Unstranded vs Stranded Additive
###    (b) Stranded Additive vs Stranded Interaction
###    (c) Unstranded vs Stranded Interaction
###  - Includes Partial R² for the added terms
### =========================

tableS1_rows <- list()

for (i in seq_along(species)) {
  spec_code <- species[i]
  message("Building Table S1 for: ", spec_code)
  
  dat_ova <- tissue_table(spec_code, "ova", "ovaries")
  dat_ova <- dat_ova[complete.cases(dat_ova[, .(TPM, enrich, CPM, CPM_plus, CPM_minus)]), ]
  
  dat_tes <- tissue_table(spec_code, "tes", "testes")
  dat_tes <- dat_tes[complete.cases(dat_tes[, .(TPM, enrich, CPM, CPM_plus, CPM_minus)]), ]
  
  do_panel <- function(df, tissue_lab) {
    n_te <- nrow(df)
    
    # Unstranded / Stranded models
    m_unstr   <- lm(TPM ~ enrich + CPM,                  data = df)
    m_str_add <- lm(TPM ~ enrich + CPM_plus + CPM_minus, data = df)
    m_str_int <- lm(TPM ~ enrich + CPM_plus * CPM_minus, data = df)
    
    # Comparisons
    cmp_U_vs_SA  <- anova(m_unstr,   m_str_add)
    cmp_SA_vs_SI <- anova(m_str_add, m_str_int)
    cmp_U_vs_SI  <- anova(m_unstr,   m_str_int)
    
    
    rbind(
      extract_row(cmp_U_vs_SA,  "Unstranded vs Stranded (additive)",           sp = spec_code, tis = tissue_lab, nte = n_te),
      extract_row(cmp_SA_vs_SI, "Stranded (additive) vs Stranded (interaction)", sp = spec_code, tis = tissue_lab, nte = n_te),
      extract_row(cmp_U_vs_SI,  "Unstranded vs Stranded (interaction)",        sp = spec_code, tis = tissue_lab, nte = n_te)
    )
  }
  
  if (nrow(dat_ova) > 3) tableS1_rows[[length(tableS1_rows) + 1]] <- do_panel(dat_ova, "ovaries")
  if (nrow(dat_tes) > 3) tableS1_rows[[length(tableS1_rows) + 1]] <- do_panel(dat_tes, "testes")
}

Table_S1_df <- data.table::rbindlist(tableS1_rows, fill = TRUE)

# Add FDR across all comparisons (BH)
if ("p_value" %in% names(Table_S1_df)) {
  Table_S1_df$p_FDR <- p.adjust(Table_S1_df$p_value, method = "BH")
}

# Optional rounding for readability
Table_S1_df$F        <- round(Table_S1_df$F, 3)
Table_S1_df$p_value  <- signif(Table_S1_df$p_value, 3)
Table_S1_df$p_FDR    <- signif(Table_S1_df$p_FDR, 3)

# Save TSV
out_s1 <- file.path(out_summary_dir, "Table_S1_TEexpr_model_comparisons.tsv")
data.table::fwrite(Table_S1_df, out_s1, sep = "\t")
message("Wrote: ", out_s1)

### =========================
### TABLE S2: Model comparisons for H3K9me3 enrichment (response)
###  - Per species × tissue, compare:
###    (a) Total piRNA vs Stranded Additive
###    (b) Stranded Additive vs Stranded Interaction
###    (c) Total piRNA vs Stranded Interaction
###  - Includes Partial R² for the added terms
### =========================

tableS2_rows <- list()

for (i in seq_along(species)) {
  spec_code <- species[i]
  message("Building Table S2 for: ", spec_code)
  
  dat_ova <- tissue_table(spec_code, "ova", "ovaries")
  dat_ova <- dat_ova[complete.cases(dat_ova[, .(enrich, CPM, CPM_plus, CPM_minus)]), ]
  
  dat_tes <- tissue_table(spec_code, "tes", "testes")
  dat_tes <- dat_tes[complete.cases(dat_tes[, .(enrich, CPM, CPM_plus, CPM_minus)]), ]
  
  do_panel <- function(df, tissue_lab) {
    n_te <- nrow(df)
    
    # Enrichment response models
    m_total   <- lm(enrich ~ CPM,                        data = df) # unstranded total piRNA
    m_add     <- lm(enrich ~ CPM_plus + CPM_minus,       data = df) # stranded additive
    m_inter   <- lm(enrich ~ CPM_plus * CPM_minus,       data = df) # stranded interaction
    
    # Comparisons
    cmp_T_vs_SA <- anova(m_total, m_add)     # does stranded additive improve over total?
    cmp_SA_vs_SI <- anova(m_add,   m_inter)  # does interaction improve over additive?
    cmp_T_vs_SI <- anova(m_total, m_inter)   # does interaction improve over total?
    
    
    rbind(
      extract_row(cmp_T_vs_SA,  "Total piRNA vs Stranded (additive)",         sp = spec_code, tis = tissue_lab, nte = n_te),
      extract_row(cmp_SA_vs_SI, "Stranded (additive) vs Stranded (interaction)", sp = spec_code, tis = tissue_lab, nte = n_te),
      extract_row(cmp_T_vs_SI,  "Total piRNA vs Stranded (interaction)",      sp = spec_code, tis = tissue_lab, nte = n_te)
    )
  }
  
  if (nrow(dat_ova) > 3) tableS2_rows[[length(tableS2_rows) + 1]] <- do_panel(dat_ova, "ovaries")
  if (nrow(dat_tes) > 3) tableS2_rows[[length(tableS2_rows) + 1]] <- do_panel(dat_tes, "testes")
}

Table_S2_df <- data.table::rbindlist(tableS2_rows, fill = TRUE)

# Add FDR across all comparisons (BH)
if ("p_value" %in% names(Table_S2_df)) {
  Table_S2_df$p_FDR <- p.adjust(Table_S2_df$p_value, method = "BH")
}

# Optional rounding for readability
Table_S2_df$F        <- round(Table_S2_df$F, 3)
Table_S2_df$p_value  <- signif(Table_S2_df$p_value, 3)
Table_S2_df$p_FDR    <- signif(Table_S2_df$p_FDR, 3)

# Save TSV
out_s2 <- file.path(out_summary_dir, "Table_S2_enrich_model_comparisons.tsv")
data.table::fwrite(Table_S2_df, out_s2, sep = "\t")
message("Wrote: ", out_s2)
