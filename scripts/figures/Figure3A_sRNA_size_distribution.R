# Figure 3A: small RNA length distributions by feature
# Organized from: raw/nasuta_group_TE_small_RNA/scripts/make_plots/sRNA_read_size_distr_v2.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)
library(patchwork)
library(grid)
library(ggrepel)
library(geomtextpath)
library(grid)
library(cowplot)

###directories
size_distr_dir <- "../../small-rna-seq/processed/subcounts/size_distr/"
sRNA_metadata_dir <- "../../reference/metadata/"
out_dir <- "../../plots/"
out_tab_dir <- "../../reference/tables/"
out_name_frac_all <- "sRNA_size_distribution_frac_reads_all_features_18_33bp_v5.pdf"
out_name_count_all <- "sRNA_size_distribution_read_counts_all_features_18_33bp_v5.pdf"
###file names
files <- list.files(path = size_distr_dir ,pattern = "_read_len_distrib") %>%
  grep(pattern = "ncRNAfiltered", value = T, invert = F) %>%
  grep(pattern = "_23_30bp", value = T, invert = T)
ncRNA_files <- list.files(path = size_distr_dir, pattern = "mappedtodvir_ncRNA")
unmapped_files <- list.files(path = size_distr_dir, pattern = "unmapped")
TE_list_file <- "nasuta_group_consesus_repeat.fasta.fai"
sRNA_metadata_file <- "srnaseq_metadata.tsv"

###open files and setup variables
sRNA_metadata <- fread(paste0(sRNA_metadata_dir, sRNA_metadata_file)) %>%
  mutate(Species_Tissue = paste0(Species, "_", Tissue))
species_tissue <- c("alb_ova", "nas_ova", "kep_ova", "sul_ova", "pal_ova",
                    "alb_tes", "nas_tes","kep_tes","sul_tes","pal_tes")

species_tissue_full <- c("D. albomicans ovaries", "D. nasuta ovaries", "D. kepuluana ovaries", "D.s. sulfurigaster ovaries", "D. pallidifrons ovaries",
                         "D. albomicans testes","D. nasuta testes","D. kepuluana testes","D.s. sulfurigaster testes","D. pallidifrons testes")
features_all <- c("Other ncRNA", "Gene", "TE", "Other Repeats",   "Unannotated")
col_labels <- c("D. albomicans", "D. nasuta", "D. kepuluana", "D.s. sulfurigaster", "D. pallidifrons")
row_labels <- c("Ovaries", "Testes")
bp_range <- data.table(c(18:50))
miRNA_bp <- 20:23

plot_list_frac <- list()
plot_list_count <- list()

fill_colors <- c(
  "Other ncRNA" = "#F6EB14",
  "Gene" = "#F29E00",
  "TE" = "#009E73",
  "Other Repeats" = "#008ECE",
  "Unannotated" = "#CC79A7"
  #"Unmapped" = "#000000"
)

si_pi_stats_list <- list()  # will collect per-replicate rows
stat_row_id <- 1

legend_df <- data.frame(
  category = names(fill_colors),
  x = 1, y = 1:length(fill_colors)
)

legend_plot <- ggplot(legend_df, aes(x = x, y = y, fill = category)) +
  geom_tile() +
  scale_fill_manual(values = fill_colors, name = "Features") +
  theme_void(base_size = 14) +  # adjust font size to match your plots
  theme(
    legend.position = "right",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 19),
    legend.key.height = unit(1.5, "lines"),
    legend.key.size = unit(1.5, "lines"),                   # Box size
    legend.key.width = unit(1.5, "lines")
  )
legend_only <- get_legend(legend_plot)
i <- 1

for (i in seq_along(species_tissue)) {
  spec_tis <- species_tissue[i]
  print(spec_tis)
  meta_spec_tis <- sRNA_metadata %>% filter(Species_Tissue == spec_tis)
  lib1 <- meta_spec_tis$Library[1]

  spec <- sub(x = spec_tis, pattern = "_.*", replacement = "")
  tis <- sub(x = spec_tis, pattern = ".*_", replacement = "")

  species_tissue_label <- grep(x = species_tissue_full,  pattern = spec, value = T) %>% grep(pattern = tis, value = T)

  reps_to_avg_tab <- data.table()
  j <- 1
  for (j in seq_along(meta_spec_tis$Library)) {
    lib <- meta_spec_tis$Library[j]

    gene_rep_file <-       grep(pattern = lib, x = files, value = T) %>% grep(pattern = "gene", value = T)
    TE_rep_file <-         grep(pattern = lib, x = files, value = T) %>% grep(pattern = "TE", value = T)
    other_rep_rep_file <-  grep(pattern = lib, x = files, value = T) %>% grep(pattern = "other_repeat", value = T)
    unassigned_rep_file <- grep(pattern = lib, x = files, value = T) %>% grep(pattern = "unassigned", value = T)
    ncRNA_file <-          grep(pattern = lib, x = ncRNA_files, value = T)
    #unmapped_file <-            grep(pattern = lib, x = unmapped_files, value = T)

    gene_rep <-           fread(paste0(size_distr_dir, gene_rep_file))       %>% mutate(feature = "Gene")
    TE_rep <-             fread(paste0(size_distr_dir, TE_rep_file))         %>% mutate(feature = "TE")
    other_repeats_rep <-  fread(paste0(size_distr_dir, other_rep_rep_file))  %>% mutate(feature = "Other Repeats")
    unassigned_rep <-     fread(paste0(size_distr_dir, unassigned_rep_file)) %>% mutate(feature = "Unannotated")

    ncRNA_rep <- merge(bp_range, fread(paste0(size_distr_dir, ncRNA_file)),  by = "V1", all.x = T)
    ncRNA_rep[is.na(V2), V2 := 0][,feature := "Other ncRNA"]
    #unmapped_rep <- merge(bp_range, fread(paste0(size_distr_dir, unmapped_file)),  by = "V1", all.x = T)
    #unmapped_rep[is.na(V2), V2 := 0][,feature := "Unmapped"]

    all_features_rep <- rbind(gene_rep, TE_rep, other_repeats_rep, ncRNA_rep, unassigned_rep) %>% filter(V1 < 51)

    ## =========================
    ## ADD: per-replicate stats (exclude Other ncRNA)
    ## =========================
    # Restrict to 18–34 bp and exclude Other ncRNA in both numerator and denominator
    stats_den_df <- all_features_rep %>%
      dplyr::filter(V1 >= 18, V1 <= 34)

    stats_num_df <- stats_den_df %>%
      dplyr::filter(feature != "Other ncRNA")

    total_18_34 <- sum(stats_den_df$V2, na.rm = TRUE)

    siRNA_count <- sum(stats_num_df$V2[stats_num_df$V1 %in% 21:22], na.rm = TRUE)
    piRNA_count <- sum(stats_num_df$V2[stats_num_df$V1 %in% 23:30], na.rm = TRUE)
    miRNA_count <- sum(stats_den_df$V2[stats_den_df$feature == "Other ncRNA" &
                                         stats_den_df$V1 %in% miRNA_bp], na.rm = TRUE)

    siRNA_pct <- ifelse(total_18_34 > 0, (siRNA_count / total_18_34) * 100, NA_real_)
    piRNA_pct <- ifelse(total_18_34 > 0, (piRNA_count / total_18_34) * 100, NA_real_)
    miRNA_pct <- ifelse(total_18_34 > 0, (miRNA_count / total_18_34) * 100, NA_real_)
    other_pct  <- ifelse(total_18_34 > 0, 100 - siRNA_pct - piRNA_pct - miRNA_pct, NA_real_)

    si_pi_stats_list[[stat_row_id]] <- data.table(
      Species        = spec,
      Tissue         = tis,
      Species_Tissue = spec_tis,
      Library        = lib,
      total_reads_18_34_incl_ncRNA  = total_18_34,

      # ---- piRNA first ----
      piRNA_count_23_30_excl_ncRNA  = piRNA_count,
      piRNA_pct_23_30               = piRNA_pct,

      # ---- siRNA second ----
      siRNA_count_21_22_excl_ncRNA  = siRNA_count,
      siRNA_pct_21_22               = siRNA_pct,

      # ---- miRNA third ----
      miRNA_count_incl_ncRNA_bp     = miRNA_count,   # uses your miRNA_bp window
      miRNA_pct_bp                  = miRNA_pct,

      # remainder of 18–34 pool
      other_pct_18_34               = other_pct
    )
    stat_row_id <- stat_row_id + 1

    reps_to_avg_tab[,paste0(lib) := all_features_rep[[2]] ]
  }

  reads_avg <- rowMeans(reps_to_avg_tab)

  reads_size_tab_all <- data.table(bp = all_features_rep[[1]],
                                   feature = all_features_rep[[3]],
                                   counts = reads_avg) %>%
    filter(bp < 34)
  reads_size_tab_all <- reads_size_tab_all %>% mutate(frac_reads = counts/sum(counts))

  reads_size_tab_all$bp <- factor(reads_size_tab_all$bp,
                                  levels = c(sort(as.character(unique(reads_size_tab_all$bp)))))
  # Prepare full pie + label table with cumulative fractions
  # Compute angles and label positions
  # --- Build pie data ---
  # Step 1: summarize pie data
  # --- Build pie slice summary ---
  pie_data <- reads_size_tab_all %>%
    filter(as.numeric(as.character(bp)) >= 23 & as.numeric(as.character(bp)) <= 30) %>%
    filter(feature != "Other ncRNA") %>%   # exclude before computing fractions
    group_by(feature) %>%
    summarise(counts = sum(counts), .groups = "drop") %>%
    mutate(
      frac = counts / sum(counts),                # recompute fraction
      percent_label = paste0(round(frac * 100), "%")
    )
  pie_data$feature <- factor(pie_data$feature, levels = features_all)

  # # --- Capping counts and fraction values ---
  # reads_size_tab_all[, capped_counts := pmin(counts, 1e7)]  # cap at 10 million
  # reads_size_tab_all[, capped_frac := pmin(frac_reads, 0.3)]  # cap at 0.3
  #
  # # --- Add asterisk labels for capped count plot ---
  # count_cap_labels <- reads_size_tab_all[, .(
  #   total_counts = sum(counts),
  #   total_capped = sum(capped_counts)
  # ), by = bp][total_counts > total_capped, .(bp, y = total_capped)]
  #
  # # --- Add asterisk labels for capped fraction plot ---
  # frac_cap_labels <- reads_size_tab_all[, .(
  #   total_frac = sum(frac_reads),
  #   total_capped = sum(capped_frac)
  # ), by = bp][total_frac > total_capped, .(bp, y = total_capped)]
  # --- Create pie chart with adaptive labels ---
  # --- Pie chart with clean labels ---
  # --- Plot ---
  # Plot
  # --- Plot ---
  # Step 3: create the pie chart
  # --- Pie chart with curved arc labels using geom_textpath ---
  pie_chart <- ggplot(pie_data, aes(x = 1, y = frac, fill = feature)) +
    geom_bar(width = 1, stat = "identity", color = "white") +
    coord_polar("y", start = 0) +

    # Curved labels drawn along the arc of each slice
    geom_textpath(
      aes(x = 1.7, label = percent_label),
      stat = "identity",
      position = position_stack(vjust = 0.5),
      text_only = TRUE,  # hide the path line itself
      size = 4,
      color = "black"
    ) +

    scale_fill_manual(values = fill_colors) +
    theme_void() +
    theme(
      legend.position = "none",

    )

  pie_chart
  pie_with_caption <- ggdraw() +
    draw_plot(pie_chart) +
    draw_label("piRNA reads",
               x = 0.5, y = 0.08,            # bottom center
               size = 14, fontface = "bold")
  pie_grob <- ggdraw(pie_with_caption)
  ### Size distribution plot (Read counts) ###
  read_size <- ggplot(data = reads_size_tab_all,
                      aes(x = bp, y = counts / 1e06,
                          fill = factor(feature, features_all))) +
    geom_col(position = "stack") +
    # geom_text(data = count_cap_labels,
    #           aes(x = bp, y = (y - 1e5) / 1e06, label = "*"),
    #           inherit.aes = FALSE,
    #           vjust = 1.2, size = 6) +
    labs(fill = "Features", y = "Read Count in Millions", x = "bp") +

    coord_cartesian(ylim = c(0, 10)) +  # visually clips but keeps full bar height
  scale_fill_manual(
    values = c("Gene" = "#E69F00", "TE" = "#009E73", "Other Repeats" = "#0072B2",
               "Other ncRNA" = "#F0E442", "Unannotated" = "#CC79A7")
  ) +
    #ggtitle(species_tissue_label) +

    theme_classic() +
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 19),
          legend.title = element_text(size = 19),
          legend.text = element_text(size = 19),
          #plot.title = element_text(size = 30, face = "italic", hjust = 0.5),
          #plot.title.position = "plot",
          legend.position = "none"
          )

  read_size <- ggdraw() +
    draw_plot(read_size) +
    draw_plot(pie_with_caption, x = 0.50, y = 0.565, width = 0.48, height = 0.48)

  read_size
  ### Size distribution plot (fraction of total read counts) ###
  read_size_frac <- ggplot(data = reads_size_tab_all,
                           aes(x = bp, y = frac_reads,
                              fill = factor(feature, features_all))) +
    geom_col(position = "stack") +
    # geom_text(data = frac_cap_labels,
    #           aes(x = bp, y = y - 0.01, label = "*"),
    #           inherit.aes = FALSE,
    #           vjust = 1.2, size = 6) +
    labs(fill = "Features", y = "Fraction of Total Reads", x = "bp") +
    coord_cartesian(ylim = c(0, 0.3)) +
    scale_fill_manual(
      values = c("Gene" = "#E69F00", "TE" = "#009E73", "Other Repeats" = "#0072B2", "Unannotated" = "#CC79A7",
                 "Other ncRNA" = "#F0E442")
    ) +
    #ggtitle(species_tissue_label) +
    theme_classic() +
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 19),
          legend.title = element_text(size = 19),
          legend.text = element_text(size = 19),
          plot.title = element_text(size = 30, face = "italic", hjust = 0.5),
          plot.title.position = "plot",
          legend.key.size = unit(1, "lines"),
          legend.key.width = unit(1, "lines"),
          legend.position = "none")
  read_size_frac <- ggdraw() +
    draw_plot(read_size_frac) +
    draw_plot(pie_with_caption, x = 0.50, y = 0.565, width = 0.48, height = 0.48)
  read_size_frac
  # out_name <- paste0(spec_tis, "_sRNA_read_size_distr.png")
  # png(file = paste0(out_dir, out_name),  width = 700, height = 700)
  # print(read_size)
  # dev.off()
  #
  # out_name_frac <- paste0(spec_tis, "_sRNA_frac_read_size_distr.png")
  # png(file = paste0(out_dir, out_name_frac),  width = 700, height = 700)
  # print(read_size_frac)
  # dev.off()

  plot_list_count[[i]] <- read_size
  plot_list_frac[[i]] <- read_size_frac
}

## =========================
## ADD: combine, summarize, print, and write TSVs
## =========================
si_pi_stats_replicates <- data.table::rbindlist(si_pi_stats_list, use.names = TRUE, fill = TRUE)

# Summary by Species_Tissue (replicate-level percentages first, then averaged)
si_pi_stats_summary <- si_pi_stats_replicates[
  , .(
    n_reps = .N,

    # piRNA first
    mean_piRNA_pct = mean(piRNA_pct_23_30, na.rm = TRUE),
    sd_piRNA_pct   = sd(piRNA_pct_23_30,   na.rm = TRUE),
    sem_piRNA_pct  = ifelse(.N > 0, sd(piRNA_pct_23_30, na.rm = TRUE)/sqrt(.N), NA_real_),

    # siRNA second
    mean_siRNA_pct = mean(siRNA_pct_21_22, na.rm = TRUE),
    sd_siRNA_pct   = sd(siRNA_pct_21_22,   na.rm = TRUE),
    sem_siRNA_pct  = ifelse(.N > 0, sd(siRNA_pct_21_22, na.rm = TRUE)/sqrt(.N), NA_real_),

    # miRNA third
    mean_miRNA_pct = mean(miRNA_pct_bp,    na.rm = TRUE),
    sd_miRNA_pct   = sd(miRNA_pct_bp,      na.rm = TRUE),
    sem_miRNA_pct  = ifelse(.N > 0, sd(miRNA_pct_bp, na.rm = TRUE)/sqrt(.N), NA_real_),

    mean_other_pct = mean(other_pct_18_34, na.rm = TRUE),
    sd_other_pct   = sd(other_pct_18_34,   na.rm = TRUE),
    sem_other_pct  = ifelse(.N > 0, sd(other_pct_18_34, na.rm = TRUE)/sqrt(.N), NA_real_)
  ),
  by = .(Species, Tissue, Species_Tissue)
][order(Species, Tissue)]

# Nicely rounded copy for console
to_print <- copy(si_pi_stats_summary)
num_cols <- c(
  "mean_piRNA_pct","sd_piRNA_pct","sem_piRNA_pct",
  "mean_siRNA_pct","sd_siRNA_pct","sem_siRNA_pct",
  "mean_miRNA_pct","sd_miRNA_pct","sem_miRNA_pct",
  "mean_other_pct","sd_other_pct","sem_other_pct"
)
to_print[, (num_cols) := lapply(.SD, function(x) round(x, 2)), .SDcols = num_cols]

cat("\n=== piRNA / siRNA / miRNA percentages by Species×Tissue (replicate-averaged; denominator = 18–34 bp includes Other ncRNA; piRNA/siRNA numerators exclude Other ncRNA; miRNA = Other ncRNA 20–23 bp) ===\n")
print(to_print)

# Write TSVs alongside your plots
fwrite(
  si_pi_stats_replicates,
  file = file.path(out_tab_dir, "sRNA_siRNA_piRNA_percentages_by_replicate_18_34bp_excl_ncRNA.tsv"),
  sep = "\t"
)

fwrite(
  si_pi_stats_summary,
  file = file.path(out_tab_dir, "sRNA_siRNA_piRNA_percentages_summary_by_Species_Tissue_18_34bp_excl_ncRNA.tsv"),
  sep = "\t"
)

cat("\nWrote:\n - ", file.path(out_tab_dir, "sRNA_piRNA_siRNA_miRNA_percentages_by_replicate_18_34bp.tsv"),
    "\n - ", file.path(out_tab_dir, "sRNA_piRNA_siRNA_miRNA_percentages_summary_by_Species_Tissue_18_34bp.tsv"), "\n")

plot_grid_frac <- wrap_plots(
  plot_list_frac,
  ncol = 5                     # 5 plots per row (no label column)
)
final_plot_frac <- cowplot::plot_grid(
  plot_grid_frac,
  legend_only,
  ncol = 2,
  rel_widths = c(1, 0.12)     # Adjust legend width as needed
)

# display

ggsave(paste0(out_dir, out_name_frac_all),
       plot = final_plot_frac,
       width = 27, height = 11, units = "in", device = "pdf"
)

plot_grid_count <- wrap_plots(
  plot_list_count,
  ncol = 5
)

final_plot_count <- cowplot::plot_grid(
  plot_grid_count,
  legend_only,
  ncol = 2,
  rel_widths = c(1, 0.12)
)

# display

ggsave(paste0(out_dir, out_name_count_all),
       plot = final_plot_count,
       width = 27, height = 11, units = "in", device = "pdf"
)

