# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# Figure 1 (panels a-f) -> plots/paper_figures/Figure_1_version_6.pdf
#
# As a batch job (the default; also hla_fine_mapping_README.md in IIBDGC_GWAS_HLA_2026, step 9b):
#   path_gwas=/path/to/ibdgwas/IIBDGC/
#   MEM=6000
#   bsub -J plot_figure_1 -q normal -G your_hpc_group \
#        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
#        -oo ${path_gwas}HLA/result/log/plot_figure_1.stdout \
#        -eo ${path_gwas}HLA/result/log/plot_figure_1.stderr \
#        "# singularity exec iibdgc_postprocess_10_singularity.sif && \
#         Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/plot_figure_1.R"
#   # when it has finished: the last line is "written: .../Figure_1_version_6.pdf (<date>, <size>)"
#   grep -E "Successfully completed|Exited with" ${path_gwas}HLA/result/log/plot_figure_1.stdout
#   grep -h -e "written:" -e "Error" ${path_gwas}HLA/result/log/plot_figure_1.std*
#
# Interactively instead (to look at the panels as they are built) - in the shell, then source() it in R:
# # singularity exec iibdgc_postprocess_10_singularity.sif   # 15 or later: ggbreak (panel e)
# MEM=6000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q cpu-interactive R
# source("~/git/IIBDGC_GWAS/scripts/other/plot_figure_1.R")
#
# Inputs it reads besides the GWAS tables: the sankey .rds of step_67 (panel d), the HLA allele
# round-1 meta-analysis (panel e) and IIBDGC_GWAS_HLA_2026/plots/cd_uc_eur_finemap_by_pocket_final.rds
# (panel f, from hla_plot_finemap_by_pocket.R --final) - re-run this after any of them changes.

# Under Rscript there is no screen: draw everything that is printed along the way (ggbreak's split
# axis in panel e, ggarrange) on a null device, so no stray Rplots.pdf lands in the working directory.
# ggsave() opens its own device for the output.
if (!interactive()) pdf(NULL)

library(rcartocolor)
library(qvalue)
library(data.table)
library(ggplot2)
library(colorspace)
library(dplyr)
library(tibble)
library(ggrepel)
library(ggpubr)
library(tidyverse)
library(scales)
library(png)
library(grid)
library(ggtext)   # the sankey .rds from step_67 draws its labels with geom_richtext
library(patchwork)   # the HLA pocket .rds from hla_plot_finemap_by_pocket.R is a patchwork
library(ggbreak)     # split y axis of the HLA allele panel (e)

rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"

# Set to TRUE to rebuild `all` from the source tables (e.g. after they change);
# otherwise the saved TSV is loaded if it exists.
rebuild_all <- TRUE   # 2026-11-18: TRUE - the saved TSV (2026-06-11) had the old phenotype classes (CD 128 / UC 118 /
                      # saturated 104 / unsaturated 269 vs S2's 121 / 108 / 105 / 285; 17 signals reclassified)

panel_name <- "Figure_1_independent_signals_effect_phenotype"
all_file   <- paste0("~/git/IIBDGC_GWAS/plots/paper_figures/", panel_name, ".tsv.gz")

# ── Build pheno_class labels ───────────────────────────────────────────────────
make_pheno_class <- function(dat, short_labels = TRUE) {
  x <- table(dat$class_region, dat$phenotype, useNA = "ifany")

  fmt <- function(prefix, n) sprintf("%s (N=%d)", prefix, n)

  if (short_labels) {
    new_cd  <- fmt("CD",              x["New signals",   "CD"])
    kno_cd  <- fmt("CD",              x["Known signals", "CD"])
    new_uc  <- fmt("UC",              x["New signals",   "UC"])
    kno_uc  <- fmt("UC",              x["Known signals", "UC"])
    new_ibs <- fmt("IBD saturated",   x["New signals",   "IBD_saturated"])
    kno_ibs <- fmt("IBD saturated",   x["Known signals", "IBD_saturated"])
    new_ibu <- fmt("IBD unsaturated", x["New signals",   "IBD_unsaturated"])
    kno_ibu <- fmt("IBD unsaturated", x["Known signals", "IBD_unsaturated"])
  } else {
    new_cd  <- fmt("New CD signal",              x["New signals",   "CD"])
    kno_cd  <- fmt("Known CD signal",            x["Known signals", "CD"])
    new_uc  <- fmt("New UC signal",              x["New signals",   "UC"])
    kno_uc  <- fmt("Known UC signal",            x["Known signals", "UC"])
    new_ibs <- fmt("New IBD saturated signal",   x["New signals",   "IBD_saturated"])
    kno_ibs <- fmt("Known IBD saturated signal", x["Known signals", "IBD_saturated"])
    new_ibu <- fmt("New IBD unsaturated signal", x["New signals",   "IBD_unsaturated"])
    kno_ibu <- fmt("Known IBD unsaturated signal", x["Known signals", "IBD_unsaturated"])
  }

  lvls <- c(new_cd, kno_cd, new_uc, kno_uc, new_ibs, kno_ibs, new_ibu, kno_ibu)

  dat$pheno_class <- NA_character_
  dat$pheno_class[dat$class_region == "New signals"   & dat$phenotype == "CD"]             <- new_cd
  dat$pheno_class[dat$class_region == "Known signals" & dat$phenotype == "CD"]             <- kno_cd
  dat$pheno_class[dat$class_region == "New signals"   & dat$phenotype == "UC"]             <- new_uc
  dat$pheno_class[dat$class_region == "Known signals" & dat$phenotype == "UC"]             <- kno_uc
  dat$pheno_class[dat$class_region == "New signals"   & dat$phenotype == "IBD_saturated"]  <- new_ibs
  dat$pheno_class[dat$class_region == "Known signals" & dat$phenotype == "IBD_saturated"]  <- kno_ibs
  dat$pheno_class[dat$class_region == "New signals"   & dat$phenotype == "IBD_unsaturated"] <- new_ibu
  dat$pheno_class[dat$class_region == "Known signals" & dat$phenotype == "IBD_unsaturated"] <- kno_ibu

  dat$pheno_class <- factor(dat$pheno_class, levels = lvls)
  dat
}

if (rebuild_all || !file.exists(all_file)) {

  # 2026-11-18: the step 60 joint-model table, the same file as Table S2 and step_67 (panel d); was
  # ..._final_join_model_with_exonic_variants.tsv.gz
  all <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/",
    "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_",
    "with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"))
  all <- as.data.frame(all)
  # phenotype classes must match Table S2 (step 42 final, 2026-11-18 re-classification: was 121 / 108 / 105 / 285)
  print(table(all$phenotype))
  stopifnot(nrow(all) == 619,
            identical(as.vector(table(factor(all$phenotype, levels = c("CD", "UC", "IBD_saturated", "IBD_unsaturated")))),
                      c(115L, 97L, 114L, 293L)))

  chr  <- sort(unique(na.omit(all$chr)))
  pheno <- c("ibd", "cd", "uc")

  # ── Load per-chromosome frequency files and merge ──────────────────────────────
  for (i in seq_along(pheno)) {

    tmp_list <- lapply(chr, function(j) {
      tmp1 <- fread(paste0(path_gwas,
        "post_imputation/2022/analysis/metaanalysis/", pheno[i], "/",
        j, "_", pheno[i],
        "_meta_eur_tier_2_noGC_PCs_firthse_formatted_A2_effect_and_alternative_",
        "with_per_sample_rate_and_avgA2freq_withNeff.txt.gz"),
        header = TRUE)
      tmp1[tmp1$MarkerName %in% all$MarkerName,
           c("MarkerName", "avgA2FREQ", "avgA2FREQ_CASES", "avgA2FREQ_CONTROLS")]
    })
    tmp <- rbindlist(tmp_list)

    suffix <- paste0("_", pheno[i], "_eur_tier_2")
    setnames(tmp, 2:4, paste0(names(tmp)[2:4], suffix))

    if (i == 1) {
      dat <- tmp
    } else {
      dat <- merge(dat, tmp, by = "MarkerName", sort = FALSE)
    }
  }

  all <- merge(all, dat, by = "MarkerName", all.x = TRUE)

  # MAF from IBD controls; pmin handles > 0.5 frequencies
  all$MAF <- pmin(all$avgA2FREQ_CONTROLS_ibd_eur_tier_2,
                  1 - all$avgA2FREQ_CONTROLS_ibd_eur_tier_2)

  # ── Classify signals ───────────────────────────────────────────────────────────
  known_classes <- c(
    "new_cojo_supervised_gw_significant_multiancestry_known_signal",
    "new_cojo_unsupervised_known_signal",
    "new_cojo_unsupervised_known_signal_known_exonic_variant",
    "new_cojo_unsupervised_new_signal_known_exonic_variant"
  )
  new_classes <- c(
    "new_cojo_supervised_gw_significant_multiancestry_new_signal",
    "new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant",
    "new_cojo_unsupervised_new_signal",
    "new_cojo_unsupervised_new_signal_new_exonic_variant"
  )

  all$class_region <- NA_character_
  all$class_region[all$class_signal_final_exome %in% known_classes] <- "Known signals"
  all$class_region[all$class_signal_final_exome %in% new_classes]   <- "New signals"

  # ── Assign effect/SE/p from the most-relevant phenotype ───────────────────────
  all$Effect <- NA_real_
  all$StdErr <- NA_real_
  all$pvalue <- NA_real_

  assign_effect <- function(dat, rows, beta_col, se_col, p_col) {
    dat$Effect[rows] <- dat[[beta_col]][rows]
    dat$StdErr[rows] <- dat[[se_col]][rows]
    dat$pvalue[rows] <- dat[[p_col]][rows]
    dat
  }

  all <- assign_effect(all, all$phenotype == "IBD_unsaturated",
                       "BETA_ibd_eur_tier_2", "SE_ibd_eur_tier_2", "P-value_ibd_eur_tier_2")
  all <- assign_effect(all, all$phenotype == "CD",
                       "BETA_cd_eur_tier_2",  "SE_cd_eur_tier_2",  "P-value_cd_eur_tier_2")
  all <- assign_effect(all, all$phenotype == "UC",
                       "BETA_uc_eur_tier_2",  "SE_uc_eur_tier_2",  "P-value_uc_eur_tier_2")

  # For IBD_saturated, use the sub-phenotype with the smaller p-value
  ibd_sat <- all$phenotype == "IBD_saturated"
  cd_better <- ibd_sat & (all$`P-value_cd_eur_tier_2` < all$`P-value_uc_eur_tier_2`)
  uc_better <- ibd_sat & (all$`P-value_cd_eur_tier_2` > all$`P-value_uc_eur_tier_2`)

  all <- assign_effect(all, cd_better,
                       "BETA_cd_eur_tier_2", "SE_cd_eur_tier_2", "P-value_cd_eur_tier_2")
  all <- assign_effect(all, uc_better,
                       "BETA_uc_eur_tier_2", "SE_uc_eur_tier_2", "P-value_uc_eur_tier_2")

  all <- make_pheno_class(all, short_labels = FALSE)  # used only for the saved TSV

  all$OR          <- exp(all$Effect)
  all$confint_low <- exp(all$Effect - 1.96 * all$StdErr)
  all$confint_up  <- exp(all$Effect + 1.96 * all$StdErr)

  all <- all[order(all$MAF, decreasing = TRUE), ]
  all$gene <- NA_character_

  fwrite(all, all_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
}

# ── Load saved table and rebuild plotting labels ──────────────────────────────
all <- fread(all_file)
all <- as.data.frame(all)
all <- make_pheno_class(all, short_labels = TRUE)

# ── Colour palette ────────────────────────────────────────────────────────────
cols <- c('#004488', '#BB5566', '#DDAA33', "#db7107")

# ── y-axis limits (shared across both panels) ─────────────────────────────────
ymax <- ceiling(max(abs(log(all$confint_low)), abs(log(all$confint_up)), na.rm = TRUE) + 0.2)
ymin <- -ymax

maf_breaks <- as.numeric(c("0.001","0.002","0.005","0.01","0.02","0.05","0.1","0.2","0.3","0.4","0.5"))

# ── Shared ggplot theme & axes ─────────────────────────────────────────────────
base_theme <- theme(
  text             = element_text(size = 14),
  legend.position  = "right",
  legend.title     = element_blank(),
  legend.key       = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.background = element_blank(),
  axis.line        = element_line(colour = "darkgrey"),
  axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1),
  plot.title       = element_text(face = "bold", size = 12),
  plot.margin      = margin(t = 0.5, b = 0.2, r = 0.2, l = 0.6, unit = "cm")
)

make_signal_plot <- function(dat, title) {
  ggplot(dat, aes(x = -log10(MAF), y = log(OR), color = pheno_class)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "lightgrey", linewidth = 0.5) +
    geom_errorbar(aes(ymin = log(confint_low), ymax = log(confint_up))) +
    geom_point() +
    geom_label_repel(
      data = filter(dat, !is.na(gene) & gene != ""),
      aes(label = gene),
      force = 20, min.segment.length = 0, seed = 42,
      nudge_x = 0.07, nudge_y = 0.07,
      show.legend = FALSE, fontface = "italic"
    ) +
    scale_color_manual(values = cols) +
    scale_x_continuous(
      trans   = "reverse",
      limits  = c(-log10(0.001), -log10(0.6)),
      breaks  = -log10(maf_breaks),
      labels  = as.character(maf_breaks)
    ) +
    scale_y_continuous(limits = c(ymin, ymax)) +
    labs(y = "log(Odds Ratio)", x = "Minor Allele Frequency", title = title) +
    base_theme
}

# ── Known signals panel ────────────────────────────────────────────────────────
known <- all[all$class_region == "Known signals", ]
known$gene[known$exonic_variant_in_ld_gene_aac %in%
             c("IL10RA:P295L", "NOD2:V793M", "CARD9:.", "ADCY7:D439E", "IL23R:G149R")] <-
  known$exonic_variant_in_ld_gene_aac[known$exonic_variant_in_ld_gene_aac %in%
             c("IL10RA:P295L", "NOD2:V793M", "CARD9:.", "ADCY7:D439E", "IL23R:G149R")]

plot_signals_1 <- make_signal_plot(known,
  sprintf("Known Independent signals, N = %d", nrow(known)))

# ── New signals panel ──────────────────────────────────────────────────────────
new <- all[all$class_region == "New signals", ]
new$gene[new$MarkerName == "chr18:49639885:T:C"] <- "LIPG"
new$gene[new$MarkerName == "chr19:43648948:A:G"] <- "PLAUR"
new$gene[new$MarkerName == "chr7:592301:G:A"]    <- "PDGFA"
new$gene[new$MarkerName == "chr3:122386581:A:G"] <- "KPNA1"
new$gene[new$exonic_variant_in_ld_gene_aac %in%
           c("PTCD1:R113W", "PTGER2:C83G", "JAK2:R1063H")] <-
  new$exonic_variant_in_ld_gene_aac[new$exonic_variant_in_ld_gene_aac %in%
           c("PTCD1:R113W", "PTGER2:C83G", "JAK2:R1063H")]

plot_signals_2 <- make_signal_plot(new,
  sprintf("New Independent signals, N = %d", nrow(new)))

plot_signals <- ggarrange(plot_signals_1, plot_signals_2, nrow = 2, labels = c("b", "c"))

# ── Sample composition bar chart ───────────────────────────────────────────────
df_totals <- tribble(
  ~ancestry, ~IBD_total, ~Controls, ~CD,    ~UC,
  "EUR",      110392,     1239781,   51983,  50070,
  "SAS",        1207,        6992,     379,    633,
  "EAS",       14393,       15456,    7372,   6862
) %>%
  mutate(
    ancestry = factor(ancestry, levels = c("EUR", "EAS", "SAS")),
    IBDu     = IBD_total - (CD + UC)
  )

df_bar <- df_totals %>%
  select(ancestry, CD, UC, IBDu) %>%
  pivot_longer(cols = c(CD, UC, IBDu), names_to = "subtype", values_to = "n") %>%
  mutate(group = "Cases") %>%
  bind_rows(
    df_totals %>% transmute(ancestry, subtype = "Controls", n = Controls, group = "Controls")
  ) %>%
  group_by(group, ancestry) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  mutate(subtype = factor(subtype, levels = c("CD", "UC", "IBDu", "Controls")))

facet_totals <- df_bar %>%
  group_by(group) %>%
  summarise(N = sum(n), .groups = "drop") %>%
  mutate(group_label = paste0(group, " (N = ", comma(N), ")"))

df_bar <- df_bar %>%
  left_join(facet_totals, by = "group") %>%
  mutate(label_n = ifelse(prop >= 0.06 & n > 0, comma(n), NA_character_))

p_bar <- ggplot(df_bar, aes(x = ancestry, y = prop, fill = subtype)) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = label_n),
    color    = "white",
    position = position_stack(vjust = 0.5),
    size     = 3.3,
    na.rm    = TRUE
  ) +
  facet_grid(group_label ~ ., scales = "free_y") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(values = c(
    "CD"       = "#004488",
    "UC"       = "#BB5566",
    "IBDu"     = "#DDAA33",
    "Controls" = "#1b9e77"
  )) +
  labs(y = "Proportion of individuals per population ancestry", x = "Population ancestry", fill = NULL) +
  theme(
    text             = element_text(size = 14),
    legend.title     = element_blank(),
    legend.position  = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.y     = element_text(size = 14),
    axis.text        = element_text(color = "black"),
    axis.line        = element_line(colour = "darkgrey"),
    strip.text       = element_text(size = 14),
    plot.margin      = margin(5, 5, 5, 5)
  )

# ── Variance explained per ancestry (sankey, panel d) ─────────────────────────
# Made by ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/
# step_67_proportion_of_variance_per_variant_per_ancestry.R (p3), which saves the ggplot as an .rds next to
# its PNG; re-run that script (up to the EUR vs AFR section is enough) only when its data, geometry or text
# size (fig1_text_scale) change. The legend, margins and other theme() settings are set here.
# If the .rds is not there yet, fall back to the PNG as a raster (keeps its aspect ratio, centred).
sankey_file <- paste0("~/git/IIBDGC_GWAS/plots/paper_figures/",
  "Supplementary_Figure_proportion_variance_per_variant_per_ancestry_sankey")
if (file.exists(paste0(sankey_file, ".rds"))) {
  p_sankey <- readRDS(paste0(sankey_file, ".rds"))
  if (!inherits(p_sankey, "ggplot"))
    stop("The sankey .rds is an old built gtable, which cannot be restyled here: re-run step_67 once to save it as a ggplot.")
  p_sankey <- p_sankey +
    guides(fill = guide_legend(ncol = 1)) +
    theme(legend.position = "right",
          legend.text     = element_text(size = 9),   # step_67 gives ~12pt (7 * fig1_text_scale)
          plot.margin     = margin(t = 0.5, b = 0.2, r = 0.2, l = 0.6, unit = "cm"))
} else {
  p_sankey <- as_ggplot(rasterGrob(readPNG(paste0(sankey_file, ".png")), interpolate = TRUE))
}

# ── HLA allele meta-analysis, marginal association (panel e) ───────────────────
# Same approach as ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_plot_alleles_unconditional.R:
# round 1 of the stepwise allele search (European, 4-digit), which conditions on nothing - the
# marginal association of each allele. One point per allele, jittered by gene, triangle up for
# risk (beta > 0) and down for protective (beta < 0), the top allele labelled beside its point.
# When the top allele dwarfs the rest (DRB1*01:03, -log10 p ~92 cd / ~140 uc), the y axis is
# split with ggbreak: a lower segment up to a cut just above the other alleles and a short upper
# one around the top allele. CD and UC side by side, sharing the gene colours; the shape legend
# is drawn once, beside UC.
hla_anc_ref    <- "European"
hla_digitnum   <- 4
hla_pheno      <- c("cd", "uc")
hla_pval_thres <- 5e-8
hla_cols <- c("#A40000FF", "#16317DFF", "#007E2FFF", "#FFCD12FF", "#B86092FF", "#721B3EFF", "#00B7A7FF", "grey")
hla_squash_ratio <- 2     # split the axis only when the top allele is > 2x the next one
hla_top_band     <- 0.5   # height of the upper segment, relative to the lower one

read_hla_round1 <- function(ph) {
  dat <- fread(paste0(path_gwas, "HLA/metaanalysis/", hla_anc_ref, "_", ph, "_", hla_digitnum,
                      "D_stepwise_round1.tsv.gz"), header = TRUE)
  dat <- dat[!is.na(dat$pvalue_meta), ]
  dat$allele_short <- gsub("HLA-4D-", "", dat$allele)
  dat$gene  <- gsub("\\*.*", "", dat$allele_short)
  dat$label <- ifelse(dat$pvalue_meta == min(dat$pvalue_meta), paste0(dat$allele_short, "  "), NA)
  # beta_meta is the log odds ratio per copy of the allele
  dat$effect <- factor(ifelse(dat$beta_meta > 0, "risk", "protective"), levels = c("risk", "protective"))
  dat$pheno <- ph
  dat
}
hla_round1 <- lapply(hla_pheno, read_hla_round1)
names(hla_round1) <- hla_pheno

hla_genes     <- sort(unique(unlist(lapply(hla_round1, function(d) d$gene))))
hla_gene_cols <- setNames(rep(hla_cols, length.out = length(hla_genes)), hla_genes)

make_hla_round1_panel <- function(dat, title, show_legend = FALSE) {
  y    <- -log10(dat$pvalue_meta)
  y    <- y[is.finite(y)]
  top  <- max(y)
  rest <- if (length(y) > 1) max(y[-which.max(y)]) else 0
  split <- rest > 0 && top > hla_squash_ratio * rest
  if (split) {
    # lower segment up to a round number just above the other alleles; the upper one centred
    # on the top allele, wide enough that its point is not clipped
    cut   <- max(pretty(c(0, rest * 1.1), n = 4))
    d     <- max(2, 0.15 * top)
    upper <- max(cut + 1, top - d)
    y_scale <- scale_y_continuous(limits = c(0, top + d), breaks = pretty(c(0, cut), n = 4))
  } else {
    y_scale <- scale_y_continuous(limits = ceiling(c(0, top * 1.2)))
  }

  p <- ggplot(dat, aes(x = gene, y = -log10(pvalue_meta), color = gene, fill = gene, shape = effect)) +
    geom_point(position = position_jitter(width = .2, seed = 0), size = 2.5, alpha = .5) +
    # beside the point rather than above it, so it stays inside the upper segment
    geom_text(
      aes(label = label),
      position = position_jitter(width = .2, seed = 0),
      color = "black", hjust = 1, vjust = 0.5, fontface = "bold", na.rm = TRUE, size = 3.5
    ) +
    geom_hline(yintercept = -log10(hla_pval_thres), linetype = "dotted", color = "grey") +
    scale_color_manual(values = hla_gene_cols, limits = hla_genes, drop = FALSE, guide = "none") +
    scale_fill_manual(values = hla_gene_cols, limits = hla_genes, drop = FALSE, guide = "none") +
    scale_shape_manual(
      values = c(risk = 24, protective = 25), drop = FALSE, name = NULL,
      labels = c(risk = "risk (beta > 0)", protective = "protective (beta < 0)"),
      guide = guide_legend(override.aes = list(fill = "grey60", color = "grey40", alpha = 1, size = 2))
    ) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    y_scale +
    labs(title = title, subtitle = "marginal association", x = "HLA gene", y = expression(-log[10](italic(p)))) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = if (show_legend) "right" else "none",
      legend.text = element_text(size = 9), legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, -4),
      plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 10),
      # ggbreak draws a second y axis on the right; keep only the left one
      axis.text.y.right = element_blank(), axis.ticks.y.right = element_blank(), axis.line.y.right = element_blank()
    )
  if (split) p <- p + scale_y_break(c(cut, upper), scales = hla_top_band, ticklabels = round(top), space = 0.1)
  # ggbreak assembles the split only when the plot is printed, so ggarrange gets the printed
  # result as a grob (as.ggplot on the ggbreak object drops the split)
  as_ggplot(grid::grid.grabExpr(print(p)))
}

p_hla_round1 <- ggarrange(
  plotlist = lapply(hla_pheno, function(ph)
    make_hla_round1_panel(hla_round1[[ph]], paste0(toupper(ph), " - classical HLA alleles"),
                          show_legend = ph == tail(hla_pheno, 1))),
  ncol = length(hla_pheno), widths = c(1, 1.3), legend = "none"
)

# ── HLA fine-mapped amino acids by pocket (panel f) ─────────────────────────────
# Made by ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_plot_finemap_by_pocket.R (cd,uc eur 5e-8 <own_list> --final):
# each disease's FINAL MODEL - the positions its stepwise search selected that stay at P_ADD < 5e-8
# in the additive leave-one-out model of its own positions (hla_fine_mapping_README.md, step 6),
# sized by variance explained given the others. It saves the panels as an .rds and copies it into
# that repo's plots/; re-run it to refresh. The round-based version is cd_uc_eur_finemap_by_pocket.rds.
# Rebuilt from the panels (rows = CD/UC, columns = class I/II) to drop the patchwork's overall title.
pocket_file <- "~/git/IIBDGC_GWAS_HLA_2026/plots/cd_uc_eur_finemap_by_pocket_final.rds"
if (!file.exists(pocket_file)) stop("panel f: ", pocket_file, " is missing - run hla_plot_finemap_by_pocket.R --final first")
message("panel f: ", pocket_file, " (", format(file.mtime(pocket_file), "%Y-%m-%d %H:%M"), ")")
pocket <- readRDS(pocket_file)
p_pocket <- wrap_plots(unlist(pocket$panels[hla_pheno], recursive = FALSE), ncol = 2, byrow = TRUE) +
  plot_layout(widths = c(3, 2), guides = "collect")
p_pocket <- as_ggplot(patchworkGrob(p_pocket))

# ── Combine and save ───────────────────────────────────────────────────────────
p_top <- ggarrange(p_bar, plot_signals, widths = c(3, 7.5), labels = c("a", ""))
p <- ggarrange(p_top, p_sankey, p_hla_round1, p_pocket, nrow = 4,
               heights = c(1, 0.75, 0.45, 0.8), labels = c("", "d", "e", "f"))

# Journal limit: 247 mm total page depth (170 mm if the legend has to fit underneath).
# The sankey (d) is shrunk to 75% of its previous relative height to make room.

fig1_file <- "/path/to/user/git/IIBDGC_GWAS/plots/paper_figures/Figure_1_version_6.pdf"
ggsave(
  fig1_file,
  p,
  width     = 170,
  height    = 247,
  dpi       = 600,
  units     = "mm",
  limitsize = TRUE,
  scale     = 2
)
message("written: ", fig1_file, " (", format(file.mtime(fig1_file), "%Y-%m-%d %H:%M"), ", ",
        file.size(fig1_file), " bytes)")

# q("no")





###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_stage3_figure1_v6.Rout
# UNCHANGED by the fix (log identical apart from the time stamp; PDF 168,627 bytes).
