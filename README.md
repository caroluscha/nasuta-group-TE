# nasuta-group-TE

Analysis code for:

> Chan C., Bachtrog D. (2026). **Reduced transposable element defense in the male germline across the *Drosophila nasuta* group.** *bioRxiv*. https://doi.org/10.64898/2026.12.17.774870

The study compares how testes and ovaries control transposable elements (TEs) in five *nasuta* group species: *D. albomicans* (alb), *D. nasuta* (nas), *D. kepuluana* (kep), *D. s. sulfurigaster* (sul) and *D. pallidifrons* (pal). It uses four kinds of data:

| Data | What it measures |
|---|---|
| WGS (male and female) | TE copy number and Y-enriched TEs |
| RNA-seq | TE and gene expression |
| ChIP-seq | H3K9me3 (and H3) enrichment over TEs and across the genome |
| small RNA-seq | piRNAs, ping-pong signatures and piRNA sequence features |

This repo is a record of the methods and code. Raw reads, alignments and genomes are not included (see [Data](#data)).

## Repository layout

```
nasuta_ova_tes_TE/
├── reference/
│   ├── genomes/          genome FASTAs and indexes (not tracked; supply your own)
│   ├── annotations/      gene, repeat, TE-only and intergenic annotations; 20 kb repeat fraction; piRNA_genes_list.txt
│   ├── te_consensus/     nasuta group TE consensus library and TE list
│   ├── srna_filters/     D. virilis ncRNA and microRNA references for small RNA filtering
│   ├── metadata/         sample sheets for each data type
│   ├── tables/           summary tables made by the pipelines; read by the figure scripts
│   └── scripts/setup/    01–13: build every reference file (run_setup.sh runs them in order)
├── wgs/                  data/raw_reads, processed/, scripts/ 01–08
├── rna-seq/              data/raw_reads, processed/, scripts/ 01–05
├── chip-seq/             data/raw_reads, processed/, scripts/ 01–08
├── small-rna-seq/        data/raw_reads, processed/, scripts/ 01–19
├── scripts/
│   ├── helper_scripts/   called by pipeline steps (enrichment, median coverage, SAM splitting)
│   ├── figures/          one script per figure (Figures 1–5, S1–S14)
│   └── tables/           Table 1
└── plots/                figure outputs
```

Each data type uses the same `processed/` scheme: `trimmed_reads/`, `<reference>_alignments/`, `<reference>_coverage/`, `featcounts/`, then data-specific folders (`enrich/`, `CPM/`, `pingpong/`, …). Scripts create these folders when they run.

## Running the analysis

All paths are relative, so run each script from its own folder (for example `cd chip-seq/scripts`). The shell scripts have SLURM headers but can also be run with `bash`.

1. **Reference setup**: put the five species genomes and *D. melanogaster* r6.61 (used as the ChIP spike-in) in `reference/genomes/`, and the gene annotations in `reference/annotations/`. Then run `reference/scripts/setup/run_setup.sh`.
2. **Pipelines**: put raw reads in each `<data type>/data/raw_reads/` and run the numbered scripts in order:
   - `wgs/scripts/01–08`: trimming, mapping to the TE library and genome, TE copy number (`nasuta_group_TE_gcov.txt`), Y-enriched TEs
   - `rna-seq/scripts/01–05`: trimming, STAR mapping, featureCounts, TE TPM (normalized to gene TPM, and per genomic copy), DESeq2
   - `chip-seq/scripts/01–08`: trimming, mapping to a species + *D. melanogaster* hybrid genome, read splitting, TE and 20 kb window counts, enrichment over input (and over H3), TE enrichment table
   - `small-rna-seq/scripts/01–19`: trimming, ncRNA filtering, genome and microRNA mapping, stable microRNA normalization, 23–30 nt piRNA counts (total, sense, antisense), read assignment to features, ping-pong overlap profiles and z-scores, piRNA sequences for logos, 20 kb window CPM
   - WGS must run before RNA-seq 04 and small RNA 10, which use TE copy number.
3. **Figures and tables**: run the scripts in `scripts/figures/` and `scripts/tables/` from those folders. Plots go to `plots/`; model summaries for Figures S13–S14 go to `reference/tables/TE_multiregress/`.

## Figures

| Figure | Script | Main inputs (made by) |
|---|---|---|
| 1A | `Figure1A_TE_expression_heatmap.R` | TE TPM table (RNA-seq 04) |
| 1B | `Figure1B_TE_male_vs_female_gDNA_coverage.R` | TE copy number, Y-enriched TEs (WGS 07, 08) |
| 1C | `Figure1C_TE_diff_express_volcano.R` | DESeq2 results (RNA-seq 05) |
| 1D | `Figure1D_TE_expression_Y_enriched_boxplot.R` | TE TPM, Y-enriched TEs |
| 2A–B | `Figure2AB_H3K9me3_genome_wide.R` | 20 kb enrichment (ChIP 07), repeat fraction (setup 10) |
| 2C | `Figure2C_TE_H3K9me3_enrichment_heatmap.R` | TE enrichment table (ChIP 08) |
| 3A, Table 2 | `Figure3A_sRNA_size_distribution.R` | read lengths by feature (small RNA 12, 13) |
| 3B | `Figure3B_piRNA_genes_diff_express_bar.R` | DESeq2 results, piRNA gene list |
| 3C | `Figure3C_TE_piRNA_CPM_heatmap.R` | TE piRNA CPM (small RNA 10) |
| 4A–C | `Figure4A/4B/4C_*.R` | filtered ping-pong z-scores (small RNA 16) |
| 5A–C | `Figure5A/5B/5C_*.R` | TE TPM, TE enrichment, TE piRNA CPM (per genomic copy) |
| S1, S3, S7 | `FigureS1/S3/S7_*_replicate_correlation.R` | replicate tables from RNA-seq 04, ChIP 08, small RNA 10 |
| S2 | `FigureS2_TE_expression_testes_vs_ovaries_dot.R` | TE TPM |
| S4, S5 | `FigureS4_H3_genome_wide.R`, `FigureS5_H3K9me3_H3_norm_genome_wide.R` | 20 kb H3 and H3-normalized enrichment (ChIP 07) |
| S6 | `FigureS6_nasuta_carcass_H3K9me3_genome_wide.R` | 20 kb carcass enrichment (ChIP 07) |
| S8 | `FigureS8_smallRNA_CPM_genome_wide.R` | 20 kb small RNA CPM (small RNA 18, 19) |
| S9 | `FigureS9_piRNA_sequence_logos.R` | piRNA read sequences (small RNA 17) |
| S10, S11 | `FigureS10/S11_*_copy_number.R` | TE TPM or piRNA CPM, TE copy number |
| S12A–C | `FigureS12A/B/C_*_all_TEs.R` | as Figure 5, all TEs |
| S13, S14 | `FigureS13_S14_TE_expression_linear_models.R` | TE TPM, TE enrichment, total / sense / antisense piRNA CPM |
| Table 1 | `scripts/tables/Table1_Y_enriched_sex_biased_TE_counts.R` | Y-enriched TEs, DESeq2 results |

## Software

- **Command line:** Trim Galore, BWA, Bowtie (v1), STAR, SAMtools, BEDTools, featureCounts (Subread), RepeatMasker, gffread, GNU parallel, Perl
- **R packages:** data.table, dplyr, stringr, forcats, ggplot2, patchwork, cowplot, gridExtra, ggsignif, geomtextpath, ggseqlogo, ComplexHeatmap, circlize, RColorBrewer, Rfast, DESeq2, broom, visreg, optparse

## Data

Sequencing data: NCBI BioProject [PRJNA1510801](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1510801) (not yet public). Sample IDs for each library are in `reference/metadata/`.

## Contact

Carolus Chan: carolus.l.chan@gmail.com
