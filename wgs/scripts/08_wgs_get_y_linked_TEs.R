# Call Y-linked (Y-enriched) TEs from normalized TE coverage
# A TE is Y-linked in a species when log2 male coverage - log2 female coverage > 1
# (more than 2x the coverage in males than in females)
# Run from wgs/scripts/:  Rscript 08_wgs_get_y_linked_TEs.R
# Output: nasuta_group_TE_yenrich.txt   (per species label: "Y-linked TEs" or "Autosome/X TEs")
#         nasuta_group_TE_log2_mvf.txt  (per species log2 male - log2 female coverage)

library(data.table)

### Directories (Relative paths from wgs/scripts/) ###
tables_dir <- "../../reference/tables/"

### File names ###
gdna_cov_file <- "nasuta_group_TE_gcov.txt"
out_name <- "nasuta_group_TE_yenrich.txt"
out_name_mvf <- "nasuta_group_TE_log2_mvf.txt"

### Define Variables ###
species <- c("alb", "nas", "kep", "sul", "pal")

### Open files ###
gdna_cov <- fread(paste0(tables_dir, gdna_cov_file))
TE_yenrich_tab <- gdna_cov[, 1, drop = FALSE]
TE_mvf_tab <- gdna_cov[, 1, drop = FALSE]
for (i in seq_along(species)) {
  spec <- species[i]
  print(spec)
  spec_ova <- paste0(spec, "_ova")
  spec_tes <- paste0(spec, "_tes")

  ova_gcov <- gdna_cov[[(spec_ova)]]
  tes_gcov <- gdna_cov[[(spec_tes)]]

  y_linked_TE <- ifelse(tes_gcov - ova_gcov > 1, "Y-linked TEs", "Autosome/X TEs")
  TE_yenrich_tab[, (spec) := y_linked_TE]
  TE_mvf_tab[, (spec) := tes_gcov - ova_gcov]
}

# all TE consensus sequences should be present
stopifnot(nrow(TE_yenrich_tab) == 318)

fwrite(TE_yenrich_tab, file = paste0(tables_dir, out_name), col.names = T, row.names = F, quote = F, sep = "\t")
fwrite(TE_mvf_tab, file = paste0(tables_dir, out_name_mvf), col.names = T, row.names = F, quote = F, sep = "\t")
