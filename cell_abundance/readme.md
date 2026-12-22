# About

This folder contains analyses of developmental changes in cell composition during human fetal liver hematopoiesis across different post-conceptional weeks (PCW).

## Overview

We used two complementary approaches to quantify cell type abundance changes across developmental stages:

1. **Milo** - Neighborhood-based differential abundance analysis on the WNN graph
2. **GLMM (Generalized Linear Mixed Model)** - Sample-level differential abundance testing with statistical modeling

## Files

- `Ctype_DA_basic.Rmd` - Basic visualization of cell type composition across developmental stages
- `Ctype_DA_plot.Rmd` - Detailed plotting of differential abundance results with significance highlighting

### `/milo`

- `01.prep_rna.R` - RNA data preprocessing, HVG selection, and Harmony batch correction
- `01.prep_atac.py` - ATAC data preprocessing with spectral embedding (SnapATAC2) and Harmony batch correction
- `02.prep_wnn.py` - Weighted Nearest Neighbor integration of RNA and ATAC modalities
- `03.milo_choose_k_p.py` - Parameter optimization for neighborhood size (k) and sampling proportion (p)
- `04.prep_milo_input.py` - Preparation of input data for Milo differential abundance testing
- `05.milo_wnn.ipynb` - Neighborhood construction and counting, and Milo differential abundance testing
- `06.export_nhood_test_res.ipynb` - Annotation of neighborhoods by cell type ("Mixed" below 70%) and donor (donor-specific at 70% or more), and export of the test results

### `/glmm`

- `Ctype_DA_Poisson_bySample.Rmd` - Poisson GLMM fitting with PCW (scaled) and sex as fixed effects, random intercepts for library, donor and batch and their interactions with cell type, and a per-cell-type PCW slope
- `CellTypeCompositionAnalysis.R` - Utility functions for count matrix creation and statistical modeling

