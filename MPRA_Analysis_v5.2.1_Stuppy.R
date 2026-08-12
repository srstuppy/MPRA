############################################################
# MPRA analysis script v5.2.1
#
# Author: Samantha Stuppy
# Lab: Diekman Lab (UNC/NCSU)
# Date: 07MAY26
#
# ------------------------- OVERVIEW -------------------------
# This script analyzes MPRA barcode-level DNA/RNA counts to:
#   (A) barcode QC + jackpot removal + sum-count filtering
#   (B) compute barcode activity log2(RNA/DNA)
#   (C) normalize activity to scrambled-negative controls (median-centered)
#   (D) test allele effects (ref vs alt) per variant using a two-sample t-test
#       with Grubbs outlier removal (single-pass) performed within each allele
#   (E) apply multiple testing corrections (BH/FDR) in multiple families:
#         - BH across ALL pairs (controls + tested)
#         - BH among eligible TESTED variants only
#         - BH within LOCUS among eligible tested (locus-level)
#         - BH among emVar controls only
#   (F) call "general activity" (separate from allele effects) using:
#         - "active" if oligo median normalized activity exceeds
#           Q90 of scrambled-negative oligo medians
#         - computed per mode (PBS, FnF, Combined) + GLOBAL pooled (PBS+FnF)
#   (G) activity density plots:
#         - Negative controls (scrambled)
#         - Active controls
#         - OA variants (higher allele median per rsID)
#         - emVar controls (higher allele median per rsID)
#   (H) compare our emVar allele effects vs Siraj/Tewhey
#
# ---------------------- KEY DEFINITIONS ---------------------
# Barcode QC:
#   For each replicate i: if rna_count_i < 10, set rna_count_i = NA
#   and set matching dna_count_i = NA.
#
# Jackpot removal:
#   Within donor×condition×oligo, remove any barcode where:
#     frac_sum_RNA = sum_RNA_new / total_sum_RNA_oligo > FRAC_SUMRNA_CUTOFF (default 0.5)
#
# Barcode-level filters (applied AFTER QC + jackpot removal):
#   Keep barcodes with:
#     sum_RNA_new in [MIN_SUM_RNA, MAX_SUM_RNA]
#     sum_DNA_new >= MIN_SUM_DNA
#
# Activity metric per barcode:
#   ratio_new = log2(sum_RNA_new / sum_DNA_new)
#
# Normalization:
#   For each donor×condition, compute median(ratio_new) among scrambled negatives,
#   then: norm_ratio = ratio_new - median_ratio
#
# Allele-effect testing:
#   For each paired variant (ref+alt), compare norm_ratio between alleles via
#   two-sample t-test (var.equal=TRUE).
#
# Outlier removal (Grubbs):
#   Within each allele (ref and alt separately), perform a single Grubbs test pass
#   (alpha=0.1). If significant, remove at most ONE outlier per allele.
#
# Activity density plots:
#   These are intentionally NOT Grubbs-based. They summarize general activity
#   distributions using per-oligo medians of norm_ratio.
############################################################

options(stringsAsFactors = FALSE)

############################
# 1) Settings (EDIT ME)
############################
FDR_CUTOFF <- 0.1

# Barcode-level filters
MIN_SUM_RNA <- 100
MAX_SUM_RNA <- 50000
MIN_SUM_DNA <- 10

# Jackpot removal
FRAC_SUMRNA_CUTOFF <- 0.5

# Outlier removal
GRUBBS_ALPHA <- 0.1

# BH eligibility for tested variants
MIN_TOTAL_RNA_FOR_BH <- 24

# Activity calling threshold
ACTIVITY_Q <- 0.90

# Density plot x-axis window (match the older plot look)
# Set to NULL for automatic
DENSITY_XLIM <- c(-1.5, 3.2)

# Publication color palettes
PALETTE_2 <- c(
  "Purple" = "#7B2CBF",
  "Teal"   = "#2EC4B6"
)

PALETTE_4 <- c(
  "Light purple" = "#B185DB",
  "Dark purple"  = "#5A189A",
  "Light teal"   = "#7FE0D7",
  "Dark teal"    = "#159A8C"
)

DONOR_COLORS <- unname(PALETTE_4)
DENSITY_COLORS <- c(
  "Negative controls" = "#B185DB",
  "Active controls" = "#5A189A",
  "OA variants" = "#7FE0D7",
  "emVar controls" = "#159A8C"
)

# Shared publication theme for consistent readability across all plot types
THEME_PUB <- theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.7, color = "black"),
    axis.ticks = element_line(linewidth = 0.7, color = "black"),
    axis.ticks.length = grid::unit(2.5, "mm"),
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12)
  )

############################
# 2) Packages
############################
needed_pkgs <- c("tidyverse", "readr", "purrr", "outliers", "readxl")
for (pkg in needed_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(purrr)
  library(outliers)
  library(readxl)
})

############################
# 3) Paths
############################
data_path     <- "12-11-25_All oligos_donors 1,2,4,5 with sumRNA 100-50k, sumDNA 10-, PBS and Fnf, oligo type coded(Sheet1).csv"
library_path  <- "MPRA_library.csv"
loci_map_path <- "1-8-26_brian_manual_assignment_of_oligos_to_loci.csv"

# Siraj/Tewhey comparison input
siraj_xlsx <- "Supp 3_MPRA emVars_Siraj Tewhey biorxiv MPRA functional dissection five cell types.xlsx"

############################
# 4) Output root
############################
output_root <- "MPRA_Analysis"
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()),
           con = file.path(output_root, "sessionInfo_v5.2.txt"))

############################
# 5) Helper functions
############################

standardize_condition <- function(x) {
  x <- trimws(as.character(x))
  key <- tolower(x)
  out <- dplyr::case_when(
    key %in% c("pbs", "p") ~ "PBS",
    key %in% c("fnf", "fn-f", "f") ~ "FnF",
    grepl("pbs", key) ~ "PBS",
    grepl("fnf", key) ~ "FnF",
    TRUE ~ x
  )
  factor(out, levels = c("PBS", "FnF", "Combined"))
}

canon <- function(x) gsub("[^a-z0-9]+", "", tolower(x))

pick_col <- function(df, candidates_canon) {
  nms <- names(df)
  cn  <- canon(nms)
  idx <- which(cn %in% candidates_canon)
  if (length(idx) == 0) return(NULL)
  nms[idx[1]]
}

is_active_control_type <- function(x) {
  key <- tolower(as.character(x))
  grepl("active", key) | grepl("positive", key) | grepl("pos", key) |
    grepl("sv40", key) | grepl("promoter", key)
}

# Extract reference and alternative nucleotide labels from IDs formatted as chr:pos:ref:alt.
# Falls back to ref/alt when nucleotide information is not present in the identifier.
get_allele_labels <- function(variant_name) {
  parts <- strsplit(as.character(variant_name), ":", fixed = TRUE)[[1]]
  if (length(parts) >= 4) {
    ref_base <- toupper(parts[length(parts) - 1])
    alt_base <- toupper(parts[length(parts)])
    if (grepl("^[ACGT]+$", ref_base) && grepl("^[ACGT]+$", alt_base)) {
      return(c(ref = ref_base, alt = alt_base))
    }
  }
  c(ref = "ref", alt = "alt")
}

make_density_plot <- function(density_df, out_png, plot_title = NULL, xlim = NULL) {
  
  density_df <- density_df %>%
    mutate(
      group = factor(group, levels = c(
        "Negative controls",
        "Active controls",
        "OA variants",
        "emVar controls"
      ))
    )
  
  p <- ggplot(density_df, aes(x = value, fill = group, color = group)) +
    geom_density(alpha = 0.25, linewidth = 1.0, adjust = 1) +
    scale_fill_manual(values = DENSITY_COLORS, drop = FALSE) +
    scale_color_manual(values = DENSITY_COLORS, drop = FALSE) +
    labs(
      title = NULL,
      x = "Median normalized log2(RNA/DNA)",
      y = "Density",
      fill = NULL,
      color = NULL
    ) +
    THEME_PUB +
    theme(legend.position = "top")
  
  # Use coord_cartesian so we don't drop data outside limits
  if (!is.null(xlim) && length(xlim) == 2) {
    p <- p + coord_cartesian(xlim = xlim)
  }
  
  ggsave(out_png, p, width = 7, height = 5, dpi = 300)
  p
}

# Single-pass Grubbs helper: remove at most one outlier if Grubbs p < alpha
grubbs_one_outlier <- function(x, alpha = 0.1) {
  x <- as.numeric(x)
  if (length(x) < 3 || all(is.na(x))) {
    return(list(keep = rep(TRUE, length(x)), removed_value = NA_real_))
  }
  gt <- tryCatch(outliers::grubbs.test(x), error = function(e) NULL)
  if (is.null(gt) || is.na(gt$p.value) || gt$p.value >= alpha) {
    return(list(keep = rep(TRUE, length(x)), removed_value = NA_real_))
  }
  alt <- tolower(gt$alternative)
  if (grepl("highest", alt)) {
    idx <- which.max(x)
  } else if (grepl("lowest", alt)) {
    idx <- which.min(x)
  } else {
    idx <- which.max(abs(x - mean(x, na.rm = TRUE)))
  }
  keep <- rep(TRUE, length(x))
  keep[idx] <- FALSE
  list(keep = keep, removed_value = x[idx])
}

############################
# 6) Read MPRA library
############################
mpra_lib <- read_csv(library_path, show_col_types = FALSE) %>%
  mutate(
    oligo_id   = dplyr::row_number(),
    oligo_name = as.character(oligo_id)
  ) %>%
  rename(library_type = type)

############################
# 7) Read Brian manual locus map
############################
loci_raw <- read_csv(loci_map_path, show_col_types = FALSE)

col_oligo    <- pick_col(loci_raw, c("oligoname", "oligo", "oligoid", "oligonumber"))
col_gene     <- pick_col(loci_raw, c("gene"))
col_locus    <- pick_col(loci_raw, c("locus", "locusnumber", "locusid"))
col_rsid     <- pick_col(loci_raw, c("rsid"))
col_category <- pick_col(loci_raw, c("category"))

if (is.null(col_oligo) || is.null(col_gene) || is.null(col_locus) || is.null(col_rsid) || is.null(col_category)) {
  stop("Could not identify required columns in Brian loci CSV. Found: ", paste(names(loci_raw), collapse = ", "))
}

loci_map <- loci_raw %>%
  transmute(
    oligo_name = as.character(.data[[col_oligo]]),
    locus_id   = as.character(.data[[col_locus]]),
    gene       = as.character(.data[[col_gene]]),
    rsID       = as.character(.data[[col_rsid]]),
    category   = as.character(.data[[col_category]])
  ) %>%
  mutate(
    across(c(oligo_name, locus_id, gene, rsID, category), ~ trimws(.)),
    category = tolower(category)
  ) %>%
  distinct(oligo_name, .keep_all = TRUE)

rs_locus_gene <- loci_map %>%
  filter(!is.na(rsID) & rsID != "", !is.na(gene) & gene != "") %>%
  distinct(rsID, locus_id, gene) %>%
  group_by(rsID) %>%
  summarise(
    locus_id = dplyr::first(na.omit(locus_id)),
    gene     = dplyr::first(na.omit(gene)),
    .groups = "drop"
  )

############################
# 8) Barcode filtering: QC + jackpot + sum filters
############################
filter_barcodes <- function(df, label) {
  
  df_num <- df %>%
    mutate(across(matches("dna_count_|rna_count_|sum_RNA|sum_DNA"),
                  ~ suppressWarnings(as.numeric(.))))
  
  # replicate trimming (RNA<10 -> NA and matching DNA->NA)
  stage1 <- df_num %>%
    mutate(
      dna_count_1 = if_else(rna_count_1 < 10, NA_real_, dna_count_1),
      rna_count_1 = if_else(rna_count_1 < 10, NA_real_, rna_count_1),
      dna_count_2 = if_else(rna_count_2 < 10, NA_real_, dna_count_2),
      rna_count_2 = if_else(rna_count_2 < 10, NA_real_, rna_count_2),
      dna_count_3 = if_else(rna_count_3 < 10, NA_real_, dna_count_3),
      rna_count_3 = if_else(rna_count_3 < 10, NA_real_, rna_count_3)
    ) %>%
    mutate(
      sum_RNA_new = rowSums(across(starts_with("rna_count_")), na.rm = TRUE),
      sum_DNA_new = rowSums(across(starts_with("dna_count_")), na.rm = TRUE)
    )
  
  # jackpot removal
  stage2 <- stage1 %>%
    group_by(donor, condition, oligo_name) %>%
    mutate(
      total_sum_RNA_oligo = sum(sum_RNA_new, na.rm = TRUE),
      frac_sum_RNA = if_else(total_sum_RNA_oligo > 0,
                             sum_RNA_new / total_sum_RNA_oligo,
                             NA_real_),
      removed_jackpot = !is.na(frac_sum_RNA) & frac_sum_RNA > FRAC_SUMRNA_CUTOFF
    ) %>%
    ungroup()
  
  kept_after_jackpot <- stage2 %>% filter(!removed_jackpot | is.na(removed_jackpot))
  
  kept_final <- kept_after_jackpot %>%
    mutate(
      pass_sum_filters = (sum_RNA_new >= MIN_SUM_RNA) &
        (sum_RNA_new <= MAX_SUM_RNA) &
        (sum_DNA_new >= MIN_SUM_DNA)
    ) %>%
    filter(pass_sum_filters) %>%
    mutate(ratio_new = log2(sum_RNA_new / sum_DNA_new))
  
  message("[QC] ", label,
          ": input_rows=", nrow(df_num),
          " | kept_rows=", nrow(kept_final))
  
  list(kept_barcodes = kept_final)
}

############################
# 9) Read barcode CSV + join library + loci map
############################
all_raw <- read_csv(data_path, show_col_types = FALSE) %>%
  mutate(
    donor      = as.factor(donor),
    condition  = standardize_condition(condition),
    plot_condition = condition,
    oligo_name = as.character(oligo_name),
    oligo_id   = suppressWarnings(as.integer(oligo_name)),
    type       = as.factor(type)
  ) %>%
  left_join(
    mpra_lib %>% select(oligo_id, rsID, seq_type, library_type, category, source),
    by = "oligo_id"
  ) %>%
  left_join(
    loci_map %>% select(oligo_name, locus_id, gene),
    by = "oligo_name"
  )

# Display donors consistently as Donor 1, 2, 3, and 4 while preserving
# the original donor IDs in the underlying data and output tables.
DONOR_LEVELS <- sort(unique(as.character(all_raw$donor)))
DONOR_LABELS <- as.character(seq_along(DONOR_LEVELS))

scrambled_raw <- all_raw %>% filter(type == "scrambled_negative")

active_ctrl_raw <- all_raw %>%
  filter(type != "scrambled_negative") %>%
  filter(is_active_control_type(type) |
           (tolower(as.character(category)) %in% c("active_control", "positive_control")) |
           (tolower(as.character(source)) %in% c("active_control", "positive_control")))

non_scrambled_raw <- all_raw %>%
  filter(type != "scrambled_negative") %>%
  filter(!is.na(oligo_id))

############################
# 10) Variant pairing table (ref/alt per rsID)
############################
nonscrambled_ids <- non_scrambled_raw %>% distinct(oligo_id) %>% pull()

variant_table <- mpra_lib %>%
  filter(oligo_id %in% nonscrambled_ids) %>%
  filter(seq_type %in% c("ref", "alt")) %>%
  group_by(rsID) %>%
  filter(any(seq_type == "ref") & any(seq_type == "alt")) %>%
  summarise(
    oligo_ref        = as.character(oligo_id[seq_type == "ref"][1]),
    oligo_alt        = as.character(oligo_id[seq_type == "alt"][1]),
    variant_id       = paste0("SNP_pair_", oligo_ref, "_", oligo_alt),
    variant_category = first(category),
    variant_source   = first(source),
    library_type     = first(library_type),
    .groups = "drop"
  ) %>%
  left_join(rs_locus_gene, by = c("rsID" = "rsID")) %>%
  mutate(locus_id = as.character(locus_id),
         gene = as.character(gene))

############################
# 11) Analyze one variant (t-test on norm_ratio; Grubbs per allele)
############################
analyze_variant <- function(df, rsid, oligo_ref, oligo_alt, variant_id, outdir) {
  
  vdat <- df %>%
    filter(oligo_name %in% c(oligo_ref, oligo_alt)) %>%
    mutate(
      allele = case_when(
        oligo_name == oligo_ref ~ "ref",
        oligo_name == oligo_alt ~ "alt"
      ),
      allele = factor(allele, levels = c("ref", "alt")),
      donor = factor(donor, levels = DONOR_LEVELS, labels = DONOR_LABELS),
      plot_condition = factor(as.character(plot_condition), levels = c("PBS", "FnF"))
    )
  
  n_outliers_removed <- 0L
  ref_outlier_value  <- NA_real_
  alt_outlier_value  <- NA_real_
  
  # Grubbs on ref
  ref_idx <- which(vdat$allele == "ref")
  if (length(ref_idx) >= 3) {
    g_ref <- grubbs_one_outlier(vdat$norm_ratio[ref_idx], alpha = GRUBBS_ALPHA)
    if (any(!g_ref$keep)) {
      drop_global <- ref_idx[which(!g_ref$keep)[1]]
      ref_outlier_value <- g_ref$removed_value
      vdat <- vdat[-drop_global, , drop = FALSE]
      n_outliers_removed <- n_outliers_removed + 1L
    }
  }
  
  # Grubbs on alt
  alt_idx <- which(vdat$allele == "alt")
  if (length(alt_idx) >= 3) {
    g_alt <- grubbs_one_outlier(vdat$norm_ratio[alt_idx], alpha = GRUBBS_ALPHA)
    if (any(!g_alt$keep)) {
      drop_global <- alt_idx[which(!g_alt$keep)[1]]
      alt_outlier_value <- g_alt$removed_value
      vdat <- vdat[-drop_global, , drop = FALSE]
      n_outliers_removed <- n_outliers_removed + 1L
    }
  }
  
  total_rna_ref   <- sum(vdat$sum_RNA_new[vdat$allele == "ref"], na.rm = TRUE)
  total_rna_alt   <- sum(vdat$sum_RNA_new[vdat$allele == "alt"], na.rm = TRUE)
  total_rna_total <- total_rna_ref + total_rna_alt
  
  n_ref <- sum(vdat$allele == "ref")
  n_alt <- sum(vdat$allele == "alt")
  
  if (n_ref < 2 || n_alt < 2) {
    return(tibble(
      variant_id = variant_id, rsid = rsid, oligo_ref = oligo_ref, oligo_alt = oligo_alt,
      p_value = NA_real_,
      mean_ref = NA_real_, mean_alt = NA_real_, diff_alt_minus_ref = NA_real_,
      median_ref = NA_real_, median_alt = NA_real_, diff_median_alt_minus_ref = NA_real_,
      n_ref = n_ref, n_alt = n_alt,
      total_rna_ref = total_rna_ref,
      total_rna_alt = total_rna_alt,
      total_rna_total = total_rna_total,
      n_outliers_removed = n_outliers_removed,
      ref_outlier_value  = ref_outlier_value,
      alt_outlier_value  = alt_outlier_value
    ))
  }
  
  t_res <- t.test(norm_ratio ~ allele, data = vdat, var.equal = TRUE)
  
  summaries <- vdat %>%
    group_by(allele) %>%
    summarise(
      mean_norm   = mean(norm_ratio, na.rm = TRUE),
      median_norm = median(norm_ratio, na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )
  
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  allele_labels <- get_allele_labels(rsid)
  set.seed(123)
  vdat_plot <- vdat %>% slice_sample(prop = 1)
  
  p <- ggplot(vdat_plot, aes(x = allele, y = norm_ratio, shape = plot_condition, color = donor)) +
    geom_jitter(width = 0.12, size = 2.5, alpha = 0.9) +
    geom_segment(
      data = summaries, inherit.aes = FALSE,
      aes(x = as.numeric(allele) - 0.25, xend = as.numeric(allele) + 0.25,
          y = mean_norm, yend = mean_norm),
      linewidth = 1.3
    ) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    scale_y_continuous(limits = c(-8, 8)) +
    scale_shape_manual(values = c(PBS = 16, FnF = 17), drop = FALSE) +
    scale_color_manual(values = setNames(DONOR_COLORS[seq_along(levels(vdat$donor))], levels(vdat$donor)), drop = FALSE) +
    scale_x_discrete(labels = allele_labels) +
    labs(title = rsid, x = NULL, y = "Normalized Activity", shape = "Condition", color = "Donor") +
    annotate("text", x = 1.5, y = 7.2, label = paste0("P value = ", signif(t_res$p.value, 3)), size = 5, color = "black") +
    THEME_PUB +
    theme(
      # Keep a full border for MPRA plots. Blank the separate axis line so the
      # lower and left edges are not drawn twice and remain the same 0.7 width.
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
      axis.line = element_blank()
    )
  
  ggsave(file.path(outdir, paste0(variant_id, ".png")), p, width = 4, height = 5, dpi = 300)
  
  tibble(
    variant_id = variant_id, rsid = rsid, oligo_ref = oligo_ref, oligo_alt = oligo_alt,
    p_value = t_res$p.value,
    mean_ref = summaries$mean_norm[summaries$allele == "ref"],
    mean_alt = summaries$mean_norm[summaries$allele == "alt"],
    diff_alt_minus_ref = summaries$mean_norm[summaries$allele == "alt"] - summaries$mean_norm[summaries$allele == "ref"],
    median_ref = summaries$median_norm[summaries$allele == "ref"],
    median_alt = summaries$median_norm[summaries$allele == "alt"],
    diff_median_alt_minus_ref = summaries$median_norm[summaries$allele == "alt"] - summaries$median_norm[summaries$allele == "ref"],
    n_ref = n_ref, n_alt = n_alt,
    total_rna_ref = total_rna_ref,
    total_rna_alt = total_rna_alt,
    total_rna_total = total_rna_total,
    n_outliers_removed = n_outliers_removed,
    ref_outlier_value  = ref_outlier_value,
    alt_outlier_value  = alt_outlier_value
  )
}


############################
# 11B) Regenerate variant plots after BH correction
############################
make_variant_plot_with_fdr <- function(nons_norm, result_row, outdir) {
  rr <- result_row
  oligo_ref <- as.character(rr$oligo_ref)
  oligo_alt <- as.character(rr$oligo_alt)
  variant_id <- as.character(rr$variant_id)
  rsid <- as.character(rr$rsID)
  plot_title <- ifelse(!is.na(rsid) & rsid != "", rsid, variant_id)
  allele_labels <- get_allele_labels(plot_title)

  vdat <- nons_norm %>%
    filter(oligo_name %in% c(oligo_ref, oligo_alt)) %>%
    mutate(
      allele = case_when(
        oligo_name == oligo_ref ~ "ref",
        oligo_name == oligo_alt ~ "alt"
      ),
      allele = factor(allele, levels = c("ref", "alt")),
      donor = factor(donor, levels = DONOR_LEVELS, labels = DONOR_LABELS),
      condition = factor(as.character(condition), levels = c("PBS", "FnF", "Combined")),
      plot_condition = factor(as.character(plot_condition), levels = c("PBS", "FnF"))
    )

  # Apply the same single-pass Grubbs removal used for the statistical test,
  # so the plot points match the reported p-value/FDR summary.
  ref_idx <- which(vdat$allele == "ref")
  if (length(ref_idx) >= 3) {
    g_ref <- grubbs_one_outlier(vdat$norm_ratio[ref_idx], alpha = GRUBBS_ALPHA)
    if (any(!g_ref$keep)) {
      drop_global <- ref_idx[which(!g_ref$keep)[1]]
      vdat <- vdat[-drop_global, , drop = FALSE]
    }
  }

  alt_idx <- which(vdat$allele == "alt")
  if (length(alt_idx) >= 3) {
    g_alt <- grubbs_one_outlier(vdat$norm_ratio[alt_idx], alpha = GRUBBS_ALPHA)
    if (any(!g_alt$keep)) {
      drop_global <- alt_idx[which(!g_alt$keep)[1]]
      vdat <- vdat[-drop_global, , drop = FALSE]
    }
  }

  summaries <- vdat %>%
    group_by(allele) %>%
    summarise(
      mean_norm = mean(norm_ratio, na.rm = TRUE),
      .groups = "drop"
    )

  # Randomize point drawing order so no donor is systematically plotted on top.
  set.seed(123)
  vdat_plot <- vdat %>% slice_sample(prop = 1)

  fmt_p <- function(x) {
    if (length(x) == 0 || is.na(x)) return("NA")
    if (x < 0.001) return(formatC(x, format = "e", digits = 2))
    signif(x, 3)
  }

  raw_p <- suppressWarnings(as.numeric(rr$p_value))
  locus_fdr <- suppressWarnings(as.numeric(rr$p_adj_tested_locus))
  emvar_fdr <- if ("p_adj_emvar_only" %in% names(rr)) suppressWarnings(as.numeric(rr$p_adj_emvar_only)) else NA_real_
  tested_global_fdr <- if ("p_adj_tested_global" %in% names(rr)) suppressWarnings(as.numeric(rr$p_adj_tested_global)) else NA_real_
  variant_class <- if ("variant_class" %in% names(rr)) as.character(rr$variant_class) else NA_character_

  # Locus FDR only exists for BH-eligible tested variants with a locus/gene grouping.
  # For emVar controls, show the emVar-only FDR so controls do not misleadingly display locus FDR = NA.
  fdr_label_name <- "Adjusted P value"
  fdr_to_show <- dplyr::case_when(
    !is.na(locus_fdr) ~ locus_fdr,
    variant_class == "emVar_control" & !is.na(emvar_fdr) ~ emvar_fdr,
    !is.na(tested_global_fdr) ~ tested_global_fdr,
    TRUE ~ NA_real_
  )

  annot_label <- paste0(
    "P value = ", fmt_p(raw_p),
    "\n", fdr_label_name, " = ", fmt_p(fdr_to_show)
  )

  p <- ggplot(vdat_plot, aes(x = allele, y = norm_ratio, shape = plot_condition, color = donor)) +
    geom_jitter(width = 0.12, size = 2.5, alpha = 0.9) +
    geom_segment(
      data = summaries, inherit.aes = FALSE,
      aes(x = as.numeric(allele) - 0.25, xend = as.numeric(allele) + 0.25,
          y = mean_norm, yend = mean_norm),
      linewidth = 1.3,
      color = "black"
    ) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    scale_y_continuous(limits = c(-8, 8)) +
    scale_shape_manual(values = c(PBS = 16, FnF = 17), drop = FALSE) +
    scale_color_manual(values = setNames(DONOR_COLORS[seq_along(levels(vdat$donor))], levels(vdat$donor)), drop = FALSE) +
    scale_x_discrete(labels = allele_labels) +
    labs(
      title = plot_title,
      x = NULL,
      y = "Normalized Activity",
      shape = "Condition",
      color = "Donor"
    ) +
    annotate("text", x = 1.5, y = 7.2, label = annot_label, size = 4.5, color = "black") +
    THEME_PUB +
    theme(
      # Keep the MPRA panel boxed while matching the 0.7 axis-line weight used
      # across the other plots. Blank axis.line to prevent doubled edges.
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
      axis.line = element_blank(),
      legend.position = "right"
    )

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(outdir, paste0(variant_id, ".png")), p, width = 5.2, height = 5.2, dpi = 300)
  invisible(p)
}

############################
# 12) Activity calling: Q90 of negative-oligo medians
############################
compute_activity_calls_q <- function(scr_norm, oligo_norm, scope_label, q = 0.90) {
  
  neg_oligo_medians <- scr_norm %>%
    filter(is.finite(norm_ratio)) %>%
    group_by(oligo_name) %>%
    summarise(neg_median = median(norm_ratio, na.rm = TRUE), .groups = "drop")
  
  q_thresh <- as.numeric(quantile(neg_oligo_medians$neg_median, probs = q, na.rm = TRUE))
  
  oligo_summ <- oligo_norm %>%
    filter(is.finite(norm_ratio)) %>%
    group_by(oligo_name) %>%
    summarise(
      median_norm_ratio = median(norm_ratio, na.rm = TRUE),
      n_measurements = n(),
      .groups = "drop"
    ) %>%
    mutate(
      active_q = median_norm_ratio > q_thresh,
      scope = scope_label
    )
  
  thresholds_tbl <- tibble(
    scope = scope_label,
    metric = paste0("neg_oligo_median_quantile_", q*100),
    value = q_thresh
  )
  
  list(oligo_calls = oligo_summ, thresholds = thresholds_tbl)
}

############################
# 13) Run one mode (PBS / FnF / Combined)
############################
run_mode <- function(mode = c("PBS", "FnF", "Combined")) {
  
  mode <- match.arg(mode)
  
  mode_dir   <- file.path(output_root, mode)
  plot_dir   <- file.path(mode_dir, "variant_plots")
  tables_dir <- file.path(mode_dir, "tables")
  plots_dir  <- file.path(mode_dir, "plots")
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  
  cat("\n\n=============================\nRUN MODE:", mode, "\n=============================\n")
  
  if (mode %in% c("PBS", "FnF")) {
    
    scr_raw  <- scrambled_raw %>% filter(condition == mode)
    nons_raw <- non_scrambled_raw %>% filter(condition == mode)
    
    scr_out  <- filter_barcodes(scr_raw,  paste0("scrambled_", mode))
    nons_out <- filter_barcodes(nons_raw, paste0("nonscrambled_", mode))
    
    scr_f  <- scr_out$kept_barcodes
    nons_f <- nons_out$kept_barcodes
    
    scrambled_medians <- scr_f %>%
      group_by(donor, condition) %>%
      summarise(median_ratio = median(ratio_new, na.rm = TRUE), n_barcodes = n(), .groups = "drop")
    
    scr_norm <- scr_f %>%
      left_join(scrambled_medians, by = c("donor", "condition")) %>%
      mutate(norm_ratio = ratio_new - median_ratio)
    
    nons_norm <- nons_f %>%
      left_join(scrambled_medians, by = c("donor", "condition")) %>%
      mutate(norm_ratio = ratio_new - median_ratio)
    
  } else {
    
    scr_pbs  <- scrambled_raw %>% filter(condition == "PBS")
    scr_fnf  <- scrambled_raw %>% filter(condition == "FnF")
    nons_pbs <- non_scrambled_raw %>% filter(condition == "PBS")
    nons_fnf <- non_scrambled_raw %>% filter(condition == "FnF")
    
    scr_pbs_out  <- filter_barcodes(scr_pbs,  "scrambled_PBS_forCombined")
    scr_fnf_out  <- filter_barcodes(scr_fnf,  "scrambled_FnF_forCombined")
    nons_pbs_out <- filter_barcodes(nons_pbs, "nonscrambled_PBS_forCombined")
    nons_fnf_out <- filter_barcodes(nons_fnf, "nonscrambled_FnF_forCombined")
    
    scr_f  <- bind_rows(scr_pbs_out$kept_barcodes,  scr_fnf_out$kept_barcodes) %>%
      mutate(condition = factor("Combined", levels = c("PBS", "FnF", "Combined")))
    nons_f <- bind_rows(nons_pbs_out$kept_barcodes, nons_fnf_out$kept_barcodes) %>%
      mutate(condition = factor("Combined", levels = c("PBS", "FnF", "Combined")))
    
    scrambled_medians <- scr_f %>%
      group_by(donor, condition) %>%
      summarise(median_ratio = median(ratio_new, na.rm = TRUE), n_barcodes = n(), .groups = "drop")
    
    scr_norm <- scr_f %>%
      left_join(scrambled_medians, by = c("donor", "condition")) %>%
      mutate(norm_ratio = ratio_new - median_ratio)
    
    nons_norm <- nons_f %>%
      left_join(scrambled_medians, by = c("donor", "condition")) %>%
      mutate(norm_ratio = ratio_new - median_ratio)
  }
  
  # Variant-level allele-effect analysis (post-Grubbs)
  results <- purrr::pmap_dfr(
    variant_table,
    ~ analyze_variant(nons_norm, ..1, ..2, ..3, ..4, plot_dir)
  )
  
  results_annot <- results %>%
    left_join(
      variant_table %>% select(variant_id, rsID, variant_category, variant_source, library_type, locus_id, gene),
      by = "variant_id"
    ) %>%
    mutate(
      mode = mode,
      locus_id = as.character(locus_id),
      gene = as.character(gene),
      rsID = as.character(rsID),
      variant_class = case_when(
        variant_category == "control" & variant_source == "Tewhey" ~ "emVar_control",
        variant_category == "control" ~ "other_control",
        variant_category == "tested"  ~ "tested_variant",
        TRUE ~ "unknown"
      ),
      median_ref_MODE = median_ref,
      median_alt_MODE = median_alt,
      p_adj_all_global = p.adjust(p_value, method = "BH"),
      sig_all_global   = !is.na(p_adj_all_global) & p_adj_all_global < FDR_CUTOFF,
      bh_eligible_tested = variant_class == "tested_variant" &
        !is.na(p_value) &
        !is.na(total_rna_total) &
        total_rna_total > MIN_TOTAL_RNA_FOR_BH
    )
  
  tested_idx <- which(results_annot$bh_eligible_tested)
  p_adj_tested <- rep(NA_real_, nrow(results_annot))
  if (length(tested_idx) > 0) {
    p_adj_tested[tested_idx] <- p.adjust(results_annot$p_value[tested_idx], method = "BH")
  }
  results_annot <- results_annot %>%
    mutate(
      p_adj_tested_global = p_adj_tested,
      sig_tested_global   = !is.na(p_adj_tested_global) & p_adj_tested_global < FDR_CUTOFF
    )
  
  emvar_idx <- which(results_annot$variant_class == "emVar_control" & !is.na(results_annot$p_value))
  p_adj_emvar <- rep(NA_real_, nrow(results_annot))
  if (length(emvar_idx) > 0) {
    p_adj_emvar[emvar_idx] <- p.adjust(results_annot$p_value[emvar_idx], method = "BH")
  }
  results_annot <- results_annot %>%
    mutate(
      p_adj_emvar_only = p_adj_emvar,
      sig_emvar_only   = !is.na(p_adj_emvar_only) & p_adj_emvar_only < FDR_CUTOFF
    )
  
  results_annot <- results_annot %>%
    mutate(
      # Prefer manual locus_id; fall back to gene if locus_id is missing.
      # This prevents all locus-FDR values becoming NA if the locus_id column is blank
      # but gene annotations are present for the tested OA variants.
      locus_bh_group = dplyr::case_when(
        !is.na(locus_id) & locus_id != "" ~ locus_id,
        !is.na(gene) & gene != "" ~ gene,
        TRUE ~ NA_character_
      )
    ) %>%
    group_by(locus_bh_group) %>%
    mutate(
      p_adj_tested_locus = {
        idx <- which(bh_eligible_tested & !is.na(locus_bh_group) & locus_bh_group != "")
        out <- rep(NA_real_, dplyr::n())
        if (length(idx) > 0) out[idx] <- p.adjust(p_value[idx], method = "BH")
        out
      },
      sig_tested_locus = !is.na(p_adj_tested_locus) & p_adj_tested_locus < FDR_CUTOFF
    ) %>%
    ungroup()
  
  # Regenerate variant plots now that locus-level BH/FDR values exist.
  # These overwrite the preliminary raw-p-only plots made inside analyze_variant().
  purrr::pwalk(
    results_annot,
    function(...) {
      rr <- tibble::tibble(...)
      make_variant_plot_with_fdr(nons_norm, rr, plot_dir)
    }
  )
  
  # Activity calling (Q90)
  activity_A <- compute_activity_calls_q(scr_norm, nons_norm, scope_label = paste0("MODE_", mode), q = ACTIVITY_Q)
  activity_oligo_A <- activity_A$oligo_calls
  thresh_A <- activity_A$thresholds
  
  # ---- Density plot dataframe (per mode): 4 groups ----
  neg_density <- scr_norm %>%
    group_by(oligo_name) %>%
    summarise(value = median(norm_ratio, na.rm = TRUE), .groups = "drop") %>%
    mutate(group = "Negative controls")
  
  active_oligos <- active_ctrl_raw %>% distinct(oligo_name) %>% pull()
  
  act_density <- nons_norm %>%
    filter(oligo_name %in% active_oligos) %>%
    group_by(oligo_name) %>%
    summarise(value = median(norm_ratio, na.rm = TRUE), .groups = "drop") %>%
    mutate(group = "Active controls")
  
  tested_pairs <- variant_table %>%
    mutate(variant_category = tolower(as.character(variant_category))) %>%
    filter(variant_category %in% c("tested", "tested_variant", "testedvariant")) %>%
    transmute(rsID, oligo_ref, oligo_alt)
  
  emvar_pairs <- variant_table %>%
    mutate(
      variant_category = tolower(as.character(variant_category)),
      variant_source   = as.character(variant_source)
    ) %>%
    filter(variant_category %in% c("control", "emvar_control", "emvar") & variant_source == "Tewhey") %>%
    transmute(rsID, oligo_ref, oligo_alt)
  
  alleles_needed <- unique(c(tested_pairs$oligo_ref, tested_pairs$oligo_alt,
                             emvar_pairs$oligo_ref,  emvar_pairs$oligo_alt))
  
  allele_medians <- nons_norm %>%
    filter(oligo_name %in% alleles_needed) %>%
    group_by(oligo_name) %>%
    summarise(med = median(norm_ratio, na.rm = TRUE), .groups = "drop")
  
  tested_variant_max <- tibble(value = numeric(0), group = character(0))
  if (nrow(tested_pairs) > 0) {
    tested_variant_max <- tested_pairs %>%
      left_join(allele_medians %>% rename(oligo_ref = oligo_name, med_ref = med), by = "oligo_ref") %>%
      left_join(allele_medians %>% rename(oligo_alt = oligo_name, med_alt = med), by = "oligo_alt") %>%
      mutate(value = pmax(med_ref, med_alt, na.rm = TRUE)) %>%
      filter(is.finite(value)) %>%
      transmute(value, group = "OA variants")
  }
  
  emvar_variant_max <- tibble(value = numeric(0), group = character(0))
  if (nrow(emvar_pairs) > 0) {
    emvar_variant_max <- emvar_pairs %>%
      left_join(allele_medians %>% rename(oligo_ref = oligo_name, med_ref = med), by = "oligo_ref") %>%
      left_join(allele_medians %>% rename(oligo_alt = oligo_name, med_alt = med), by = "oligo_alt") %>%
      mutate(value = pmax(med_ref, med_alt, na.rm = TRUE)) %>%
      filter(is.finite(value)) %>%
      transmute(value, group = "emVar controls")
  }
  
  density_df <- bind_rows(neg_density, act_density, tested_variant_max, emvar_variant_max) %>%
    filter(is.finite(value))
  
  message("[DENSITY] ", mode, " counts by group:")
  print(density_df %>% count(group), n = 20)
  
  write_csv(density_df, file.path(tables_dir, paste0("DENSITY_plot_dataframe_", mode, ".csv")))
  make_density_plot(
    density_df,
    out_png = file.path(plots_dir, paste0("Density_Activity_", mode, ".png")),
    plot_title = paste0("Activity distributions (", mode, ")"),
    xlim = DENSITY_XLIM
  )
  
  # Save outputs
  write_csv(results_annot, file.path(tables_dir, paste0("ALLSNP_all_pairs_with_annotations_and_BH_", mode, ".csv")))
  write_csv(activity_oligo_A, file.path(tables_dir, paste0("ACTIVITY_calls_per_oligo_", mode, "_Q", ACTIVITY_Q*100, ".csv")))
  write_csv(thresh_A, file.path(tables_dir, paste0("ACTIVITY_threshold_", mode, "_Q", ACTIVITY_Q*100, ".csv")))
  
  invisible(list(
    results_annot = results_annot,
    nons_norm = nons_norm,
    scr_norm = scr_norm
  ))
}

############################
# 14) Run all 3 modes
############################
res_PBS      <- run_mode("PBS")
res_FnF      <- run_mode("FnF")
res_Combined <- run_mode("Combined")

############################
# 14B) GLOBAL pooled activity density plot (PBS+FnF): 4 groups
############################
global_dir <- file.path(output_root, "Global_Activity_Q90")
global_tables <- file.path(global_dir, "tables")
global_plots  <- file.path(global_dir, "plots")
dir.create(global_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(global_plots,  recursive = TRUE, showWarnings = FALSE)

nons_global <- bind_rows(res_PBS$nons_norm, res_FnF$nons_norm)
scr_global  <- bind_rows(res_PBS$scr_norm,  res_FnF$scr_norm)

activity_G <- compute_activity_calls_q(scr_global, nons_global, scope_label = "GLOBAL_PBSplusFnF", q = ACTIVITY_Q)
write_csv(activity_G$oligo_calls, file.path(global_tables, paste0("ACTIVITY_calls_per_oligo_GLOBAL_Q", ACTIVITY_Q*100, ".csv")))
write_csv(activity_G$thresholds,  file.path(global_tables, paste0("ACTIVITY_threshold_GLOBAL_Q", ACTIVITY_Q*100, ".csv")))

neg_density_G <- scr_global %>%
  group_by(oligo_name) %>%
  summarise(value = median(norm_ratio, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = "Negative controls")

active_oligos <- active_ctrl_raw %>% distinct(oligo_name) %>% pull()
act_density_G <- nons_global %>%
  filter(oligo_name %in% active_oligos) %>%
  group_by(oligo_name) %>%
  summarise(value = median(norm_ratio, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = "Active controls")

tested_pairs_G <- variant_table %>%
  mutate(variant_category = tolower(as.character(variant_category))) %>%
  filter(variant_category %in% c("tested", "tested_variant", "testedvariant")) %>%
  transmute(rsID, oligo_ref, oligo_alt)

emvar_pairs_G <- variant_table %>%
  mutate(
    variant_category = tolower(as.character(variant_category)),
    variant_source   = as.character(variant_source)
  ) %>%
  filter(variant_category %in% c("control", "emvar_control", "emvar") & variant_source == "Tewhey") %>%
  transmute(rsID, oligo_ref, oligo_alt)

alleles_needed_G <- unique(c(tested_pairs_G$oligo_ref, tested_pairs_G$oligo_alt,
                             emvar_pairs_G$oligo_ref,  emvar_pairs_G$oligo_alt))

allele_medians_G <- nons_global %>%
  filter(oligo_name %in% alleles_needed_G) %>%
  group_by(oligo_name) %>%
  summarise(med = median(norm_ratio, na.rm = TRUE), .groups = "drop")

tested_variant_max_G <- tibble(value = numeric(0), group = character(0))
if (nrow(tested_pairs_G) > 0) {
  tested_variant_max_G <- tested_pairs_G %>%
    left_join(allele_medians_G %>% rename(oligo_ref = oligo_name, med_ref = med), by = "oligo_ref") %>%
    left_join(allele_medians_G %>% rename(oligo_alt = oligo_name, med_alt = med), by = "oligo_alt") %>%
    mutate(value = pmax(med_ref, med_alt, na.rm = TRUE)) %>%
    filter(is.finite(value)) %>%
    transmute(value, group = "OA variants")
}

emvar_variant_max_G <- tibble(value = numeric(0), group = character(0))
if (nrow(emvar_pairs_G) > 0) {
  emvar_variant_max_G <- emvar_pairs_G %>%
    left_join(allele_medians_G %>% rename(oligo_ref = oligo_name, med_ref = med), by = "oligo_ref") %>%
    left_join(allele_medians_G %>% rename(oligo_alt = oligo_name, med_alt = med), by = "oligo_alt") %>%
    mutate(value = pmax(med_ref, med_alt, na.rm = TRUE)) %>%
    filter(is.finite(value)) %>%
    transmute(value, group = "emVar controls")
}

density_df_G <- bind_rows(
  neg_density_G,
  act_density_G,
  tested_variant_max_G,
  emvar_variant_max_G
) %>%
  filter(is.finite(value))

message("[DENSITY GLOBAL] counts by group:")
print(density_df_G %>% count(group), n = 20)

write_csv(density_df_G, file.path(global_tables, "DENSITY_plot_dataframe_GLOBAL.csv"))

make_density_plot(
  density_df_G,
  out_png = file.path(global_plots, "Density_Activity_GLOBAL.png"),
  plot_title = "Activity distributions (GLOBAL pooled PBS+FnF)",
  xlim = DENSITY_XLIM
)

############################################################
# 15) Siraj/Tewhey vs Our emVar controls (Emma-style)
############################################################
# Assumption (per you): our "rsID" in v5 output matches Siraj "variant" key.
############################################################

EXCLUDE_KEY <- "chr17:33571546:G:A"   # exclude this key for EMMA50
AX_LIM <- c(-1, 1)
SIRAJ_CELL_LINES <- c("HEPG2", "K562", "SKNSH")
MODES <- c("PBS", "FnF", "Combined")
VERSIONS <- c("ALL", "EMMA50")
Y_TYPES <- c("RAW", "POST_GRUBBS")

siraj_out_dir <- file.path(output_root, "siraj_comparison_postgrubbs")
dir.create(siraj_out_dir, recursive = TRUE, showWarnings = FALSE)

find_col <- function(df, patterns, label_for_error) {
  cn <- names(df)
  cc <- canon(cn)
  hits <- unique(unlist(lapply(patterns, function(p) which(str_detect(cc, canon(p))))))
  if (length(hits) == 0) {
    stop(paste0(
      "Could not find column for ", label_for_error, ".\n",
      "Tried patterns: ", paste(patterns, collapse = " | "), "\n",
      "First columns are:\n",
      paste(head(cn, 40), collapse = ", "), "\n..."
    ))
  }
  cn[hits[1]]
}

safe_r2 <- function(df) {
  if (nrow(df) < 3 || length(unique(df$siraj_x)) < 2) return(NA_real_)
  summary(lm(our_y ~ siraj_x, data = df))$r.squared
}

make_siraj_plot <- function(df, mode, version, ytype, r2_for_label, out_png) {
  
  hl <- df %>%
    filter(rsID == EXCLUDE_KEY) %>%
    filter(siraj_x >= AX_LIM[1], siraj_x <= AX_LIM[2],
           our_y   >= AX_LIM[1], our_y   <= AX_LIM[2])
  
  p <- ggplot(df, aes(x = siraj_x, y = our_y, color = cell_line)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 1) +
    geom_vline(xintercept = 0, linetype = "dotted") +
    geom_hline(yintercept = 0, linetype = "dotted") +
    scale_color_manual(
      values = c(
        HEPG2 = "#7B2CBF",
        K562  = "#2EC4B6",
        SKNSH = "#A2A0A0"
      ),
      drop = FALSE
    ) +
    scale_x_continuous(limits = AX_LIM) +
    scale_y_continuous(limits = AX_LIM) +
    labs(
      title = "",
      x = "Siraj et al. log2FC",
      y = "Piedade et al. log2FC",
      color = "Cell line"
    ) +
    annotate(
      "text",
      x = AX_LIM[2], y = AX_LIM[2],
      label = paste0("R² = ", ifelse(is.na(r2_for_label), "NA", round(r2_for_label, 3))),
      hjust = 1, vjust = 1,
      size = 4.2, fontface = "bold"
    ) +
    THEME_PUB
  
  if (nrow(hl) > 0) {
    p <- p +
      geom_point(
        data = hl,
        aes(x = siraj_x, y = our_y),
        inherit.aes = FALSE,
        shape = 21,
        size = 6,
        stroke = 1.6,
        fill = NA,
        color = "black"
      ) +
      geom_text(
        data = hl %>% slice(1),
        aes(x = siraj_x, y = our_y),
        inherit.aes = FALSE,
        label = "rs11080327",
        fontface = "bold",
        size = 4.0,
        nudge_y = -0.10,
        hjust = 0.5
      )
  }
  
  ggsave(out_png, p, width = 7, height = 5, dpi = 300)
}

message("\nReading Siraj/Tewhey: ", siraj_xlsx)
siraj <- read_excel(siraj_xlsx, sheet = 1, skip = 1)

variant_col <- find_col(siraj, c("^variant$", "variant"), "Siraj variant key")

a1_cols <- list(
  HEPG2 = find_col(siraj, c("allele1.*log2fc.*hepg2"), "allele1 log2FC HEPG2"),
  K562  = find_col(siraj, c("allele1.*log2fc.*k562"),  "allele1 log2FC K562"),
  SKNSH = find_col(siraj, c("allele1.*log2fc.*sknsh"), "allele1 log2FC SKNSH")
)
a2_cols <- list(
  HEPG2 = find_col(siraj, c("allele2.*log2fc.*hepg2"), "allele2 log2FC HEPG2"),
  K562  = find_col(siraj, c("allele2.*log2fc.*k562"),  "allele2 log2FC K562"),
  SKNSH = find_col(siraj, c("allele2.*log2fc.*sknsh"), "allele2 log2FC SKNSH")
)

siraj_long <- bind_rows(lapply(SIRAJ_CELL_LINES, function(cl) {
  tibble(
    rsID = as.character(siraj[[variant_col]]),
    cell_line = cl,
    siraj_x = as.numeric(siraj[[a2_cols[[cl]]]]) - as.numeric(siraj[[a1_cols[[cl]]]])
  )
})) %>%
  filter(!is.na(rsID), rsID != "", !is.na(siraj_x))

read_our_mode_for_siraj <- function(mode) {
  f <- file.path(output_root, mode, "tables",
                 paste0("ALLSNP_all_pairs_with_annotations_and_BH_", mode, ".csv"))
  if (!file.exists(f)) stop("Missing v5.2 output table: ", f)
  
  df <- read_csv(f, show_col_types = FALSE)
  
  rsid_col <- if ("rsID" %in% names(df)) "rsID" else if ("rsid" %in% names(df)) "rsid" else stop("No rsID/rsid column found.")
  df <- df %>% mutate(rsID = as.character(.data[[rsid_col]]))
  
  if (!("median_alt_MODE" %in% names(df) && "median_ref_MODE" %in% names(df))) {
    stop("v5.2 output missing median_alt_MODE / median_ref_MODE in: ", f)
  }
  
  df %>%
    filter(variant_class == "emVar_control") %>%
    transmute(
      rsID = rsID,
      our_raw  = as.numeric(diff_alt_minus_ref),
      our_post = as.numeric(median_alt_MODE) - as.numeric(median_ref_MODE),
      n_outliers_removed = suppressWarnings(as.integer(n_outliers_removed))
    ) %>%
    filter(!is.na(rsID), rsID != "") %>%
    filter(!is.na(our_raw) | !is.na(our_post))
}

summary_rows <- list()

for (mode in MODES) {
  
  message("\n====================")
  message("SIRAJ MODE: ", mode)
  message("====================")
  
  our_df <- read_our_mode_for_siraj(mode)
  
  for (ytype in Y_TYPES) {
    
    our_y_df <- our_df %>%
      transmute(
        rsID,
        our_y = if (ytype == "RAW") our_raw else our_post,
        n_outliers_removed
      ) %>%
      filter(!is.na(our_y))
    
    for (version in VERSIONS) {
      
      joined <- our_y_df %>%
        inner_join(siraj_long, by = "rsID") %>%
        filter(!is.na(siraj_x), !is.na(our_y))
      
      if (version == "EMMA50") {
        joined <- joined %>% filter(rsID != EXCLUDE_KEY)
      }
      
      if (nrow(joined) == 0) {
        warning("0 joined points for ", mode, " / ", ytype, " / ", version, ". Skipping.")
        next
      }
      
      r2_all <- safe_r2(joined)
      
      joined_in_limits <- joined %>%
        filter(siraj_x >= AX_LIM[1], siraj_x <= AX_LIM[2],
               our_y   >= AX_LIM[1], our_y   <= AX_LIM[2])
      r2_in_limits <- safe_r2(joined_in_limits)
      
      csv_name <- paste0("joined_", mode, "_", ytype, "_", version, ".csv")
      write_csv(joined, file.path(siraj_out_dir, csv_name))
      
      png_name <- paste0("XY_", mode, "_", ytype, "_", version, ".png")
      out_png <- file.path(siraj_out_dir, png_name)
      
      make_siraj_plot(joined, mode, version, ytype, r2_in_limits, out_png)
      
      summary_rows[[length(summary_rows) + 1]] <- tibble(
        mode = mode,
        ytype = ytype,
        version = version,
        excluded_variant = ifelse(version == "EMMA50", EXCLUDE_KEY, NA_character_),
        n_points_joined = nrow(joined),
        n_rsids_joined = n_distinct(joined$rsID),
        n_points_in_limits = nrow(joined_in_limits),
        n_rsids_in_limits = n_distinct(joined_in_limits$rsID),
        r2_all_joined = r2_all,
        r2_in_limits = r2_in_limits,
        out_png = out_png,
        out_csv = file.path(siraj_out_dir, csv_name)
      )
    }
  }
}

summary_df <- bind_rows(summary_rows) %>%
  arrange(mode, ytype, version)

summary_path <- file.path(siraj_out_dir, "R2_summary_PBS_FnF_Combined_RAW_vs_POSTGRUBBS_ALL_vs_EMMA50.csv")
write_csv(summary_df, summary_path)

message("\nSaved Siraj summary: ", normalizePath(summary_path))
message("Saved Siraj plots/CSVs under: ", normalizePath(siraj_out_dir))
message("\nDONE (v5.2).\n")

print(summary_df, n = 200)




############################################################
# Regenerate only SNP_pair_1082_1081 with rs11080327 title
############################################################

target_ids <- c("SNP_pair_1082_1081", "SNP_pair_1081_1082")

# Find the result row for this oligo pair
target_row <- res_Combined$results_annot %>%
  dplyr::filter(variant_id %in% target_ids)

if (nrow(target_row) != 1) {
  stop(
    "Expected exactly one result for oligo pair 1081/1082, but found ",
    nrow(target_row),
    "."
  )
}

# Recreate only this plot using the existing function and in-memory results
target_plot_dir <- file.path(output_root, "Combined", "variant_plots")

p_rs11080327 <- make_variant_plot_with_fdr(
  nons_norm = res_Combined$nons_norm,
  result_row = target_row,
  outdir = target_plot_dir
)

# Replace only the displayed title
p_rs11080327 <- p_rs11080327 +
  labs(title = "rs11080327")

# Overwrite the existing PNG
target_filename <- paste0(target_row$variant_id[[1]], ".png")

ggsave(
  filename = file.path(target_plot_dir, target_filename),
  plot = p_rs11080327,
  width = 5.2,
  height = 5.2,
  dpi = 300
)

message(
  "Updated plot title and saved: ",
  file.path(target_plot_dir, target_filename)
)




############################################################
# Manually fix nucleotide labels for rs1895062 and rs10948
############################################################

manual_allele_labels <- list(
  rs1895062 = c(ref = "A", alt = "G"),
  rs10948   = c(ref = "G", alt = "T")
)

target_plot_dir <- file.path(
  output_root,
  "Combined",
  "variant_plots"
)

find_rsid_row <- function(data, rsid) {
  row_match <- apply(
    data,
    1,
    function(x) any(grepl(rsid, as.character(x), fixed = TRUE), na.rm = TRUE)
  )
  
  result <- data[row_match, , drop = FALSE]
  
  if (nrow(result) == 0) {
    stop("No annotation row found for ", rsid)
  }
  
  result[1, , drop = FALSE]
}

for (current_rsid in names(manual_allele_labels)) {
  
  target_row <- find_rsid_row(
    res_Combined$results_annot,
    current_rsid
  )
  
  updated_plot <- make_variant_plot_with_fdr(
    nons_norm = res_Combined$nons_norm,
    result_row = target_row,
    outdir = target_plot_dir
  ) +
    scale_x_discrete(
      limits = c("ref", "alt"),
      labels = manual_allele_labels[[current_rsid]]
    ) +
    labs(x = NULL)
  
  matching_pngs <- list.files(
    target_plot_dir,
    pattern = paste0(current_rsid, ".*\\.png$"),
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  output_png <- if (length(matching_pngs) > 0) {
    matching_pngs[[1]]
  } else {
    file.path(target_plot_dir, paste0(current_rsid, ".png"))
  }
  
  ggsave(
    filename = output_png,
    plot = updated_plot,
    width = 5.2,
    height = 5.2,
    units = "in",
    dpi = 300
  )
  
  message("Saved updated plot: ", output_png)
}

