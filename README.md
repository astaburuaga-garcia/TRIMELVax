# TRIMELvax – Analysis Code

Analysis scripts for the manuscript:

> **Early Neutrophil Infiltration Promotes TRIMELVax-Induced Antitumor Immunity by Linking Local Inflammation to Tumor Control**
> Pérez-Baños et al.
> [Journal, year, DOI]

## Data

The raw data files required to run these scripts are archived on Zenodo:

[![DOI](https://zenodo.org/badge/DOI/https://doi.org/10.5281/zenodo.19134075.svg)](https://doi.org/10.5281/zenodo.19134075)

Download the CSV files and place them according to the directory structure described in each script header.

## Scripts

### `RTqPCR_analysis.R`

Differential gene expression analysis of RT² Profiler PCR Array data (Mouse Inflammatory Cytokines & Receptors, Qiagen PAMM-011Z). Uses limma with empirical Bayes moderation to compare three vaccine formulations (TrimelVax, GVax, B16Vax) against PBS at 6 h and 24 h post-vaccination.

**Outputs:** volcano plots, log₂FC heatmap with significance stars, confidence-interval forest plots, Venn diagram, supplementary results table.

### `flow_cytometry_analysis.R`

Exploratory statistical analysis of flow cytometry data across four treatment groups (TRIMELVax, GVax, PBS, TRIMELVax +Ly6G) at four timepoints (12, 24, 48, 72 h). Performs pairwise Mann–Whitney U tests with Benjamini–Hochberg FDR correction per cell type.

**Outputs:** annotated box plots with median trend lines, per-dataset CSV tables of all pairwise results.

## Requirements

R ≥ 4.0 with the following packages:

**RTqPCR_analysis.R:**
readr, stringr, dplyr, tidyr, tibble, purrr, ggplot2, cowplot, ggridges, ggpubr, patchwork, viridis, circlize, ComplexHeatmap, limma, EnhancedVolcano, VennDiagram

**flow_cytometry_analysis.R:**
tidyverse

## Reproducibility

Both scripts print `sessionInfo()` at completion. The R environment used for the published results is recorded in the manuscript supplementary materials.

## Contact

rosario.astaburuaga@charite.de
