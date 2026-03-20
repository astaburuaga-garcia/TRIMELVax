#!/usr/bin/env Rscript
# ============================================================================
# TRIMELvax – Flow Cytometry Statistical Analysis
#
# Description : Exploratory statistical analysis of flow cytometry data
#               comparing four treatment groups (TRIMELVax, GVax, PBS,
#               TRIMELVax +Ly6G) in C57BL/6 mice across four timepoints
#               (12, 24, 48, 72 h post-vaccination).
#
# Datasets    :
#   dt1 – Total APCs
#   dt2 – Dendritic cell (DC) subpopulations
#   dt3 – DC subpopulations, CFSE⁺ (vaccine-derived)
#   dt4 – DC subpopulations, CFSE⁻ (host-derived)
#
# Statistical approach:
#   • For each cell type, all pairwise comparisons between treatments are
#     performed at each timepoint using the Mann–Whitney U test
#     (Wilcoxon rank-sum, two-sided, normal approximation for ties).
#   • Multiple-testing correction: Benjamini–Hochberg FDR applied across
#     all pairwise comparisons within each cell type (pooling timepoints).
#   • This analysis is framed as exploratory; significance threshold is
#     FDR-adjusted p < 0.05.
#   • The biological replicate is the individual mouse (n = 4–5 per group
#     per timepoint). Non-parametric tests are used because normality
#     cannot be reliably assessed at these sample sizes.
#
# Outputs     : Box plots with overlaid median trend lines and stacked
#               significance labels; per-dataset CSV tables of all
#               pairwise test results.
#
# Author      : Rosario Astaburuaga-García
# ============================================================================


# ── 0. Setup ────────────────────────────────────────────────────────────────

## 0a. Packages ------------------------------------------------------------
library(tidyverse)

## 0b. Working directories -------------------------------------------------
#data_dir   <- ""
#setwd(data_dir)

## 0c. Colour palette & label abbreviations --------------------------------
col_treatment <- c(
  "Gvax"            = "darkgreen",
  "PBS"             = "black",
  "TRIMELVax"       = "red",
  "TRIMELVax +Ly6G" = "blue"
)

## Short labels used in significance annotations (e.g., "TvP*")
abbrev <- c(
  "Gvax"            = "G",
  "PBS"             = "P",
  "TRIMELVax"       = "T",
  "TRIMELVax +Ly6G" = "TL"
)


# ── 1. Helper functions ─────────────────────────────────────────────────────

# --------------------------------------------------------------------
# 1a. Data import & tidying
# --------------------------------------------------------------------
#' Read a flow cytometry CSV, coerce Value to numeric (handles comma
#' decimal separators), remove missing/zero entries, assign within-group
#' replicate indices, and set timepoint factor levels.
prep_data <- function(file, sep = ";") {
  read.csv(file, sep = sep) %>%
    mutate(Value = as.numeric(str_replace(Value, ",", "."))) %>%
    filter(!is.na(Value), Value != 0) %>%
    group_by(cell_type, time.point, treatment) %>%
    mutate(replicates = row_number()) %>%
    ungroup() %>%
    mutate(time.point = factor(time.point, levels = c(12, 24, 48, 72)))
}

# --------------------------------------------------------------------
# 1b. All pairwise Mann–Whitney U tests with BH correction
# --------------------------------------------------------------------
#' For every cell_type × timepoint combination, perform all pairwise
#' Wilcoxon rank-sum tests between treatments. BH FDR correction is
#' applied across all comparisons within each cell type (pooling
#' timepoints), so that the correction reflects the full testing burden
#' per biological readout.
#'
#' Pairs with fewer than 2 observations per group are skipped.
run_mw_pairwise <- function(df) {
  treatments <- sort(unique(df$treatment))
  pairs      <- combn(treatments, 2, simplify = FALSE)
  
  raw <- df %>%
    group_by(cell_type, time.point) %>%
    group_split() %>%
    map_dfr(function(d) {
      ct <- unique(d$cell_type)
      tp <- unique(d$time.point)
      
      map_dfr(pairs, function(pair) {
        vals1 <- d %>% filter(treatment == pair[1]) %>% pull(Value)
        vals2 <- d %>% filter(treatment == pair[2]) %>% pull(Value)
        
        ## Require at least 2 observations per group
        if (length(vals1) < 2 | length(vals2) < 2) return(NULL)
        
        wt <- wilcox.test(vals1, vals2, exact = FALSE)
        
        tibble(
          cell_type  = ct,
          time.point = tp,
          group1     = pair[1],
          group2     = pair[2],
          comparison = paste0(pair[1], " vs ", pair[2]),
          p_raw      = wt$p.value
        )
      })
    })
  
  ## BH correction within each cell type (across all timepoints)
  raw %>%
    ungroup() %>%
    group_by(cell_type) %>%
    mutate(p_adj = p.adjust(p_raw, method = "BH")) %>%
    ungroup()
}

# --------------------------------------------------------------------
# 1c. Build stacked significance labels for plotting
# --------------------------------------------------------------------
#' Convert significant results (FDR < 0.05) into compact text labels
#' ("TvP*", "GvP**", etc.) and position them above the highest data
#' point in each facet panel.
make_sig_labels <- function(results, df) {
  results %>%
    filter(p_adj < 0.05) %>%
    mutate(
      star = case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01  ~ "**",
        p_adj < 0.05  ~ "*"
      ),
      pair_label = paste0(abbrev[group1], "v", abbrev[group2], star)
    ) %>%
    group_by(cell_type, time.point) %>%
    summarise(label = paste(pair_label, collapse = "\n"), .groups = "drop") %>%
    ## y-position: slightly above the tallest value per panel × timepoint
    left_join(
      df %>%
        group_by(cell_type, time.point) %>%
        summarise(ymax = max(Value, na.rm = TRUE), .groups = "drop"),
      by = c("cell_type", "time.point")
    ) %>%
    left_join(
      df %>%
        group_by(cell_type) %>%
        summarise(facet_max = max(Value, na.rm = TRUE), .groups = "drop"),
      by = "cell_type"
    ) %>%
    mutate(y_pos = ymax + facet_max * 0.05)
}


# ── 2. Plotting function ───────────────────────────────────────────────────

#' Generate a box plot with overlaid median trend lines and stacked
#' significance annotations for each cell type × timepoint panel.
#'
#' @param df         Tidied flow cytometry data frame (from prep_data)
#' @param ylab_text  Y-axis label
#' @param use_facet  If TRUE, facet by cell_type with free y-scales
plot_flow <- function(df, ylab_text, use_facet = TRUE) {
  
  ## Median values for the trend lines
  medians <- df %>%
    group_by(cell_type, time.point, treatment) %>%
    summarise(median_val = median(Value, na.rm = TRUE), .groups = "drop")
  
  ## Statistical testing & label generation
  results    <- run_mw_pairwise(df)
  sig_labels <- make_sig_labels(results, df)
  
  ## Base plot: box plots + median trend lines
  p <- ggplot(df, aes(x = time.point, y = Value, color = treatment)) +
    geom_boxplot(position = position_dodge(width = 0), linewidth = 0.3) +
    geom_line(
      data     = medians,
      aes(x = time.point, y = median_val, group = treatment),
      position = position_dodge(width = 0),
      linewidth = 0.7
    ) +
    geom_point(
      data     = medians,
      aes(x = time.point, y = median_val),
      position = position_dodge(width = 0),
      size     = 1.5
    ) +
    scale_color_manual(values = col_treatment) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    labs(y = ylab_text, x = "Time (h)") +
    theme_linedraw()
  
  ## Optional faceting by cell type
  
  if (use_facet) {
    p <- p + facet_wrap(~cell_type, scales = "free")
  }
  
  ## Add significance labels where present
  if (nrow(sig_labels) > 0) {
    p <- p + geom_text(
      data        = sig_labels,
      aes(x = time.point, y = y_pos, label = label),
      inherit.aes = FALSE,
      size        = 3.5,
      lineheight  = 0.8,
      vjust       = 0,
      fontface    = "bold"
    )
  }
  
  p
}


# ── 3. Load data ───────────────────────────────────────────────────────────

dt1 <- prep_data("flow1_APC_totales.csv")
dt2 <- prep_data("flow2_poblaciones_CDs.csv")
dt3 <- prep_data("flow3_sub_CDs_CFSE_pos.csv")
dt4 <- prep_data("flow4_sub_CDs_CFSE_neg.csv")


# ── 4. Generate plots & save ───────────────────────────────────────────────

p1 <- plot_flow(dt1, "APC totales",          use_facet = FALSE)
p2 <- plot_flow(dt2, "Number of cells")
p3 <- plot_flow(dt3, "Number of cells CFSE+")
p4 <- plot_flow(dt4, "Number of cells CFSE-")

p1; ggsave("MW_dt1_APC_totales.png",              last_plot(), width = 10, height = 8)
p2; ggsave("MW_dt2_poblaciones_CDs.png",           last_plot(), width = 10, height = 8)
p3; ggsave("MW_dt3_poblaciones_CDs_CFSE_pos.png",  last_plot(), width = 10, height = 8)
p4; ggsave("MW_dt4_poblaciones_CDs_CFSE_neg.png",  last_plot(), width = 10, height = 8)


# ── 5. Export statistical results tables ────────────────────────────────────
#
# Each CSV contains all pairwise Mann–Whitney results for every
# cell_type × timepoint combination, with both raw and BH-adjusted p-values.

save_results <- function(df, filename) {
  results <- run_mw_pairwise(df)
  write.csv(results, filename, row.names = FALSE)
}

save_results(dt1, "MW_BH_dt1_APC_totales.csv")
save_results(dt2, "MW_BH_dt2_poblaciones_CDs.csv")
save_results(dt3, "MW_BH_dt3_CFSE_pos.csv")
save_results(dt4, "MW_BH_dt4_CFSE_neg.csv")

message("Flow cytometry analysis complete. Plots and tables saved to: ", output_dir)


# ── Session info (for reproducibility) ──────────────────────────────────────
sessionInfo()