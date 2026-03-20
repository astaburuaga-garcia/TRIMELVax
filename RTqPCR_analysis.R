#!/usr/bin/env Rscript
# ============================================================================
# TRIMELvax – RT² Profiler PCR Array Analysis (limma)
#
# Description : Differential gene-expression analysis of the Mouse
#               Inflammatory Cytokines & Receptors RT² Profiler PCR Array
#               (Qiagen, cat. PAMM-011Z) data comparing three vaccine
#               formulations (TrimelVax, GVax, B16Vax) against a PBS
#               control in C57BL/6 mice at 6 h and 24 h post-vaccination.
#
# Statistical approach:
#   • Input values are −ΔCt (negative delta-Ct), so that higher values
#     correspond to higher expression. ΔCt is computed per sample as
#     Ct_gene − mean(Ct_housekeeping).
#   • Linear modelling with limma (Ritchie et al., 2015) using empirical
#     Bayes moderation of gene-wise variances. A batch covariate accounts
#     for the two independent experimental batches (N1/N2 vs N3/N4).
#   • Each biological replicate is an independent RNA pool from a separate
#     mouse (not a technical replicate).
#   • Significance thresholds: |log₂FC| ≥ 1 AND Benjamini–Hochberg
#     FDR-adjusted p < 0.05.
#
# Outputs     : Volcano plots, heatmap, confidence-interval forest plots,
#               Venn diagram, and a supplementary CSV of all limma results.
#
# Author      : Rosario Astaburuaga-García
# ============================================================================


# ── 0. Setup ────────────────────────────────────────────────────────────────

## 0a. Working directory ---------------------------------------------------
#dirpath <- ""
#setwd(dirpath)

## 0b. Packages ------------------------------------------------------------
library(readr)
library(stringr)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(cowplot)
library(ggridges)
library(ggpubr)
library(patchwork)
library(viridis)
library(circlize)
library(ComplexHeatmap)
library(limma)
library(EnhancedVolcano)
library(VennDiagram)

## 0c. Resolve namespace conflicts -----------------------------------------
rename   <- dplyr::rename
select   <- dplyr::select
filter   <- dplyr::filter
group_by <- dplyr::group_by
count    <- dplyr::count

## 0d. Global ggplot theme -------------------------------------------------
theme_set(theme_classic(base_size = 13))

## 0e. Significance thresholds ---------------------------------------------
logfc_cutoff <- 1      # |log₂FC| ≥ 1  (i.e., ≥ 2-fold change)
p_cutoff     <- 0.05   # Benjamini–Hochberg FDR-adjusted p-value


# ── 1. Import & tidy data ───────────────────────────────────────────────────

## Raw Ct values exported from the RT² Profiler software.
## Columns 1–25 contain the well annotation plus per-sample Ct values.
CTvalues <- read.csv(
  file.path(dirpath, "RTqPCR_CTvalues"),
  header = TRUE, sep = ";"
)
CTvalues <- CTvalues[, 1:25]


## Standardise treatment label capitalisation
colnames(CTvalues) <- str_replace(colnames(CTvalues), "Gvax", "GVax")

## Pivot to long format and parse sample identifiers from column names.
## Naming convention: <Treatment>_<Replicate>_<Timepoint>
CTvalues <- CTvalues %>%
  pivot_longer(
    cols      = -c(well, well_position, target_name),
    names_to  = "sample",
    values_to = "CT"
  ) %>%
  mutate(
    treatment = str_split(sample, "_", simplify = TRUE)[, 1],
    replicate = str_split(sample, "_", simplify = TRUE)[, 2],
    timepoint = as.numeric(str_split(sample, "_", simplify = TRUE)[, 3])
  ) %>%
  rename(gene = target_name)

## B16Vax replicates were run in batch 2 (slots N3/N4); relabel the
## original N1/N2 labels so that replicate IDs are unique across treatments.
CTvalues <- CTvalues %>%
  mutate(
    replicate = case_when(
      treatment == "B16Vax" & replicate == "N1" ~ "N3",
      treatment == "B16Vax" & replicate == "N2" ~ "N4",
      TRUE ~ replicate
    )
  ) %>%
  mutate(sample = paste0(treatment, "_", replicate, "_", timepoint))

## Set factor levels for consistent ordering in plots and models
CTvalues <- CTvalues %>%
  mutate(
    timepoint = factor(timepoint, levels = c("6", "24")),
    treatment = factor(treatment, levels = c("PBS", "GVax", "B16Vax", "TrimelVax")),
    replicate = factor(replicate, levels = c("N1", "N2", "N3", "N4"))
  )


# ── 2. Colour palettes ─────────────────────────────────────────────────────

color_treatment <- c(
  "PBS"       = "#677BC0",
  "GVax"      = "#5BB76C",
  "TrimelVax" = "#B75866",
  "B16Vax"    = "darkcyan"
)

color_replicates <- viridis(4)
names(color_replicates) <- c("N1", "N2", "N3", "N4")

color_timepoint <- c("6" = "orange2", "24" = "#9B58B3")

color_treatment_timepoint <- c(
  "PBS_6"        = "#677BC0",  "PBS_24"       = "darkblue",
  "GVax_6"       = "#5BB76C",  "GVax_24"      = "darkgreen",
  "TrimelVax_6"  = "#B75866",  "TrimelVax_24" = "darkred",
  "B16Vax_6"     = "darkcyan", "B16Vax_24"    = "#004C4C"
)


# ── 3. Pre-processing: ΔCt and fold-change ──────────────────────────────────
#
# The RT² Profiler array includes five housekeeping-gene wells (H01–H05).
# For each sample we compute:
#   ΔCt   = Ct_gene − mean(Ct_housekeeping)
#   ΔΔCt  = ΔCt_vaccine − ΔCt_PBS       (matched by replicate & timepoint)
#   FC    = 2^(−ΔΔCt)
#
# Wells H01–H12 (row H) are controls and are excluded from downstream analysis.

data <- CTvalues %>%
  ## Housekeeping-gene mean per sample (wells H1–H5)
  group_by(sample, treatment, replicate, timepoint) %>%
  mutate(mean_H = mean(CT[well_position %in% paste0("H", 1:5)], na.rm = TRUE)) %>%
  ungroup() %>%
  ## ΔCt
  mutate(dCT = CT - mean_H) %>%
  ## ΔΔCt (PBS as reference, matched by replicate and timepoint)
  group_by(gene, replicate, timepoint) %>%
  mutate(ddCT = dCT - dCT[treatment == "PBS"]) %>%
  ungroup() %>%
  ## Fold change
  mutate(FC = 2^(-ddCT)) %>%
  ## Re-enforce factor levels after grouping
  
  mutate(
    timepoint = factor(timepoint, levels = c("6", "24")),
    treatment = factor(treatment, levels = c("PBS", "GVax", "B16Vax", "TrimelVax")),
    replicate = factor(replicate, levels = c("N1", "N2", "N3", "N4"))
  ) %>%
  ## Remove control wells (entire row H)
  filter(!well_position %in% paste0("H", 1:12))


# ── 4. Limma: helper functions ──────────────────────────────────────────────
#
# We analyse each timepoint independently. The expression matrix uses −ΔCt
# (sign-flipped) so that higher values = higher expression — consistent with
# standard microarray conventions for limma.
#
# A batch covariate (batch1 = N1/N2; batch2 = N3/N4) is included in the
# design matrix to account for the two independent experimental runs.

#' Build a gene × sample expression matrix of −ΔCt values for a given timepoint
make_exprs_mat <- function(df, tp) {
  df %>%
    filter(timepoint == tp) %>%
    mutate(
      batch = factor(
        ifelse(replicate %in% c("N1", "N2"), "batch1", "batch2"),
        levels = c("batch1", "batch2")
      ),
      dCT = -dCT
    ) %>%
    select(sample, gene, dCT) %>%
    pivot_wider(names_from = sample, values_from = dCT) %>%
    column_to_rownames("gene") %>%
    as.matrix()
}

#' Build a sample-level design data frame for model.matrix()
make_design_df <- function(df, tp) {
  df %>%
    filter(timepoint == tp) %>%
    mutate(
      batch = factor(
        ifelse(replicate %in% c("N1", "N2"), "batch1", "batch2"),
        levels = c("batch1", "batch2")
      ),
      dCT = -dCT
    ) %>%
    select(gene, sample, treatment, replicate, batch, dCT) %>%
    pivot_wider(names_from = gene, values_from = dCT) %>%
    column_to_rownames("sample") %>%
    select(-replicate)
}


# ── 5. Limma analysis – 6 h ────────────────────────────────────────────────

y6         <- make_design_df(data, tp = 6)
exprs_mat6 <- make_exprs_mat(data, tp = 6)

## Design matrix: treatment effect + batch covariate
design6 <- model.matrix(~ treatment + batch, data = y6)
colnames(design6) <- str_replace(colnames(design6), ":", ".")

## Contrasts: each vaccine vs PBS (the intercept/reference)
contrasts6 <- makeContrasts(
  B16Vax_vs_PBS_at6    = treatmentB16Vax,
  GVax_vs_PBS_at6      = treatmentGVax,
  TrimelVax_vs_PBS_at6 = treatmentTrimelVax,
  levels = design6
)

## Fit, apply contrasts, and moderate with empirical Bayes
fit6 <- lmFit(exprs_mat6, design6)
fit6 <- contrasts.fit(fit6, contrasts6)
fit6 <- eBayes(fit6)

## Collect results for all contrasts into a single data frame
all_results6 <- map_dfr(
  colnames(contrasts6),
  ~ topTable(fit6, coef = .x, number = Inf, confint = TRUE) %>%
    mutate(contrast = .x) %>%
    rownames_to_column("gene")
)


# ── 6. Limma analysis – 24 h ───────────────────────────────────────────────

y24         <- make_design_df(data, tp = 24)
exprs_mat24 <- make_exprs_mat(data, tp = 24)

design24 <- model.matrix(~ treatment + batch, data = y24)
colnames(design24) <- str_replace(colnames(design24), ":", ".")

contrasts24 <- makeContrasts(
  B16Vax_vs_PBS_at24    = treatmentB16Vax,
  GVax_vs_PBS_at24      = treatmentGVax,
  TrimelVax_vs_PBS_at24 = treatmentTrimelVax,
  levels = design24
)

fit24 <- lmFit(exprs_mat24, design24)
fit24 <- contrasts.fit(fit24, contrasts24)
fit24 <- eBayes(fit24)

all_results24 <- map_dfr(
  colnames(contrasts24),
  ~ topTable(fit24, coef = .x, number = Inf, confint = TRUE) %>%
    mutate(contrast = .x) %>%
    rownames_to_column("gene")
)


# ── 7. Volcano plots ───────────────────────────────────────────────────────

#' Generate an EnhancedVolcano plot for a single contrast
make_volcano <- function(fit_obj, contrast_name) {
  res <- topTable(fit_obj, coef = contrast_name, number = Inf, confint = TRUE)
  EnhancedVolcano(
    res,
    lab             = rownames(res),
    x               = "logFC",
    y               = "adj.P.Val",
    ylab            = bquote(~-Log[10] ~ "(FDR)"),
    title           = contrast_name,
    subtitle        = paste0("FDR < ", p_cutoff, " & |log2FC| \u2265 ", logfc_cutoff),
    pCutoff         = p_cutoff,
    FCcutoff        = logfc_cutoff,
    pointSize       = 2,
    labSize         = 5,
    col             = c("grey70", "#4575B4", "#D73027", "#984EA3"),
    legendLabels    = c("NS", "FC only", "FDR only", "FDR & FC"),
    drawConnectors  = TRUE,
    widthConnectors = 0.5,
    colConnectors   = "grey50",
    maxoverlapsConnectors = Inf,
    max.overlaps    = Inf
  )
}

## 6 h volcano panels
volcano_list6 <- lapply(colnames(contrasts6), function(cn) make_volcano(fit6, cn))
volcano_combined_6h <- volcano_list6[[1]] | volcano_list6[[2]] | volcano_list6[[3]]
print(volcano_combined_6h)

## 24 h volcano panels
volcano_list24 <- lapply(colnames(contrasts24), function(cn) make_volcano(fit24, cn))
volcano_combined_24h <- volcano_list24[[1]] | volcano_list24[[2]] | volcano_list24[[3]]
print(volcano_combined_24h)


# ── 8. Heatmap of log₂FC across all contrasts ──────────────────────────────

## Merge 6 h and 24 h results with short contrast labels
all <- bind_rows(
  all_results6 %>%
    mutate(contrast = paste0(str_split(contrast, "_", simplify = TRUE)[, 1], "_6h")),
  all_results24 %>%
    mutate(contrast = paste0(str_split(contrast, "_", simplify = TRUE)[, 1], "_24h"))
)

## log₂FC matrix (genes × contrasts)
mat <- all %>%
  select(gene, contrast, logFC) %>%
  pivot_wider(names_from = contrast, values_from = logFC) %>%
  column_to_rownames("gene")

## Significance-star matrix for cell annotations
mat_pval <- all %>%
  mutate(significance = case_when(
    adj.P.Val <= 0.001 ~ "***",
    adj.P.Val <= 0.01  ~ "**",
    adj.P.Val <= 0.05  ~ "*",
    TRUE               ~ " "
  )) %>%
  select(gene, contrast, significance) %>%
  pivot_wider(names_from = contrast, values_from = significance) %>%
  column_to_rownames("gene")

## Column annotation: treatment identity
ha <- HeatmapAnnotation(
  treatment = str_split(colnames(mat), "_", simplify = TRUE)[, 1],
  col       = list(treatment = color_treatment)
)

## Draw heatmap split by timepoint
ht <- Heatmap(
  mat,
  name             = "log2FC\n(limma)",
  top_annotation   = ha,
  show_column_names = FALSE,
  cluster_column_slices = TRUE,
  column_split = factor(
    str_split(colnames(mat), "_", simplify = TRUE)[, 2],
    levels = c("6h", "24h")
  ),
  col = colorRamp2(c(-3, 0, 3), c("#4575B4", "white", "#D73027")),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(mat_pval[i, j], x, y, gp = gpar(fontsize = 20))
  }
)

draw(ht)


# ── 9. Confidence-interval forest plots ─────────────────────────────────────

#' Forest plot of significant DEGs with 95% CIs, showing shared genes across
#' vaccines with diamond shapes. Genes are ordered by mean log₂FC so that
#' up- and down-regulated genes cluster visually.
ci_plot_shared <- function(results_df, contrast_pattern, title_label) {
  sig <- results_df %>%
    filter(abs(logFC) >= logfc_cutoff, adj.P.Val < p_cutoff) %>%
    filter(str_detect(contrast, contrast_pattern)) %>%
    mutate(vaccine = str_split(contrast, "_", simplify = TRUE)[, 1])
  
  if (nrow(sig) == 0) {
    message("No significant genes for: ", title_label)
    return(NULL)
  }
  
  ## Order genes by mean effect size
  gene_order <- sig %>%
    group_by(gene) %>%
    summarise(mean_logFC = mean(logFC), .groups = "drop") %>%
    arrange(mean_logFC) %>%
    pull(gene)
  
  ## Annotate genes found in more than one vaccine
  
  n_vaccines <- sig %>%
    group_by(gene) %>%
    summarise(n_vaccines = n_distinct(vaccine), .groups = "drop")
  
  sig <- sig %>%
    left_join(n_vaccines, by = "gene") %>%
    mutate(
      gene   = factor(gene, levels = gene_order),
      shared = ifelse(n_vaccines > 1, "shared", "unique")
    )
  
  pd <- position_dodge(width = 0.5)
  
  ggplot(sig, aes(x = logFC, y = gene, color = vaccine,
                  xmin = CI.L, xmax = CI.R, shape = shared)) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff),
               linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
    geom_errorbarh(height = 0, linewidth = 0.7, position = pd, alpha = 0.8) +
    geom_point(size = 3, position = pd) +
    scale_color_manual(values = color_treatment, name = "Vaccine") +
    scale_shape_manual(
      values = c("shared" = 18, "unique" = 16),
      name   = "Gene found in"
    ) +
    labs(
      x        = "log\u2082 Fold Change (95% CI)",
      y        = NULL,
      title    = title_label,
      subtitle = paste0(
        "FDR < ", p_cutoff, " & |log\u2082FC| \u2265 ", logfc_cutoff,
        "  \u25C6 = shared across \u22652 vaccines  \u25CF = unique"
      )
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position    = "right",
      axis.text.y        = element_text(size = 9),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4)
    )
}

## Per-timepoint CI plots
p_ci_6  <- ci_plot_shared(all_results6,  "at6",  "Significant DEGs \u2013 6 h")
p_ci_24 <- ci_plot_shared(all_results24, "at24", "Significant DEGs \u2013 24 h")

if (!is.null(p_ci_6))  print(p_ci_6)
if (!is.null(p_ci_24)) print(p_ci_24)


# ── 10. Combined forest plot (6 h + 24 h) ──────────────────────────────────

all_combined <- bind_rows(
  all_results6  %>% mutate(timepoint = "6 h"),
  all_results24 %>% mutate(timepoint = "24 h")
) %>%
  filter(adj.P.Val < p_cutoff, abs(logFC) >= logfc_cutoff) %>%
  mutate(
    vaccine   = factor(
      str_split(contrast, "_", simplify = TRUE)[, 1],
      levels = c("GVax", "B16Vax", "TrimelVax")
    ),
    timepoint = factor(timepoint, levels = c("6 h", "24 h"))
  )

gene_order <- all_combined %>%
  group_by(gene) %>%
  summarise(mean_logFC = mean(logFC), .groups = "drop") %>%
  arrange(mean_logFC) %>%
  pull(gene)

pd <- position_dodge(width = 0.65)

p_combined_ci <- all_combined %>%
  mutate(gene = factor(gene, levels = gene_order)) %>%
  ggplot(aes(x = logFC, y = gene, color = vaccine, group = vaccine)) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
  geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff),
             linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_hline(aes(yintercept = as.integer(gene)),
             color = "grey92", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI.L, xmax = CI.R),
                 height = 0.25, linewidth = 0.6, alpha = 0.7,
                 position = pd) +
  geom_point(aes(shape = timepoint), size = 3, position = pd) +
  scale_color_manual(values = color_treatment, name = "Vaccine") +
  scale_shape_manual(values = c("6 h" = 16, "24 h" = 17), name = "Timepoint") +
  scale_x_continuous(
    expand = expansion(mult = 0.05),
    labels = scales::label_number(style_positive = "plus")
  ) +
  labs(
    x        = "log\u2082 Fold Change (95% CI)",
    y        = NULL,
    title    = "Significant DEGs \u2013 6 h and 24 h",
    subtitle = paste0(
      "FDR < ", p_cutoff, "  &  |log\u2082FC| \u2265 ", logfc_cutoff,
      "   \u25CF = 6 h   \u25B2 = 24 h"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position    = "right",
    legend.box         = "vertical",
    axis.text.y        = element_text(size = 9),
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.major.y = element_blank()
  ) +
  coord_cartesian(clip = "off")

print(p_combined_ci)


# ── 11. Venn diagram – upregulated DEGs at 6 h ─────────────────────────────

gene_lists_up <- all %>%
  filter(logFC >= logfc_cutoff, adj.P.Val < p_cutoff) %>%
  filter(str_detect(contrast, "_6h")) %>%
  mutate(vaccine = factor(
    str_split(contrast, "_", simplify = TRUE)[, 1],
    levels = c("GVax", "B16Vax", "TrimelVax")
  )) %>%
  select(gene, vaccine) %>%
  group_by(vaccine) %>%
  summarise(genes = list(gene), .groups = "drop") %>%
  deframe()

if (length(gene_lists_up) >= 2) {
  fill_colors <- c("GVax" = "#5BB76C", "B16Vax" = "darkcyan", "TrimelVax" = "#B75866")
  venn_plot <- venn.diagram(
    x              = gene_lists_up,
    category.names = names(gene_lists_up),
    filename       = NULL,
    col            = "black",
    fill           = fill_colors[names(gene_lists_up)],
    alpha          = 0.5,
    cex            = 1.5,
    fontface       = "bold",
    cat.cex        = 1.5,
    cat.fontface   = "bold",
    margin         = 0.1
  )
  pdf("venn6_up.pdf", height = 7, width = 10)
  grid.draw(venn_plot)
  dev.off()
} else {
  message("Fewer than 2 groups have upregulated genes at FDR < ", p_cutoff)
}


# ── 12. Export supplementary table ──────────────────────────────────────────
#
# Combined limma results for all contrasts at both timepoints.
# Columns include: gene, logFC, CI.L, CI.R, AveExpr, t, P.Value,
# adj.P.Val (BH-FDR), B, and contrast label.

write.csv(all, "all_results_limma_6h_24h_independent.csv", row.names = FALSE)

message("Analysis complete. Results saved to: all_results_limma_6h_24h_independent.csv")


# ── Session info (for reproducibility) ──────────────────────────────────────
sessionInfo()