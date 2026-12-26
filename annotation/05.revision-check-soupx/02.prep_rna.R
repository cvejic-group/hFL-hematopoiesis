#!/usr/bin/env Rscript

# run on Rstudio server 432
# nohup Rscript 02.prep_rna.R > logs/02.prep_rna.log &

options(future.globals.maxSize = 20 * 1024^3)

.libPaths("/work/home/project/project1/devm_r432/renv/library/R-4.3/x86_64-pc-linux-gnu")

library(tidyverse)

# srat
library(Seurat)
library(SeuratWrappers)
library(harmony)
reticulate::use_condaenv("/work/home/software/anaconda3/envs/scanpy")
source("/work/DevM_analysis/utils/utils.R")

# load
work_dir <- "/work/DevM_analysis/07.mixture/soupx_wnn"
data_dir <- file.path(work_dir, "data")

# cellmeta
cm <- read_csv("/work/DevM_analysis/01.annotation/10.integration_joint_clean/data/FL_wnn_cellmeta.v02.csv") |>
  dplyr::select(barcode = `...1`, anno_wnn_v51, libraryID, donorID, Batch, PCW) |>
  column_to_rownames("barcode")

# soupx
count_spx <- qs2::qs_read("/work/DevM_analysis/data/SoupX/FL_snRNA_SoupX_counts_261026.qs")
stopifnot(length(intersect(colnames(count_spx), rownames(cm))) == nrow(cm))
cm <- cm[colnames(count_spx), ]

# make srat
srat <- CreateSeuratObject(
  counts = count_spx,
  assay = "RNA",
  meta.data = cm
)
srat
# norm
srat <- NormalizeData(srat, verbose = FALSE)

# HVGs in each lib
srat_lst <- SplitObject(srat, split.by = "libraryID")
srat_lst <- lapply(srat_lst, function(i) {
  i |>
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
})
HVGs <- SelectIntegrationFeatures(
  object.list = srat_lst,
  nfeatures = 3000
)
# remove MT from HVGs
VariableFeatures(srat) <- grep(pattern = "MT-", x = HVGs, value = TRUE, invert = TRUE)

# PCA
srat <- srat |>
  ScaleData(features = VariableFeatures(srat), vars.to.regress = c("nCount_RNA", "nFeature_RNA")) |>
  RunPCA(features = VariableFeatures(srat), npcs = 100)

# PC number
ncomps <- ncomps_signi_pegasus(srat)
srat@misc$ncomps <- ncomps
ncomps

# Harmony theta=2 for library and donor
set.seed(1)
srat <- RunHarmony(srat,
  group.by.vars = c("libraryID", "donorID"),
  theta = c(2, 2),
  lambda = c(1, 1),
  dims.use = 1:ncomps,
  plot_convergence = TRUE
)
srat <- RunUMAP(srat, n.neighbors = 20, reduction = "harmony", dims = 1:ncomps)
srat <- FindNeighbors(srat, reduction = "harmony", dims = 1:ncomps)

# save
srat
saveRDS(srat, file = file.path(data_dir, "FL_rna_clustered.v00.rds"))

# to h5ad
new_obj <- srat
# assay5 to assay3 (sceasy works only for old Seurat obj)
new_obj[["RNA"]] <- as(object = new_obj[["RNA"]], Class = "Assay")
new_obj
# HVGs compatible with scanpy
new_obj[["RNA"]]@meta.features <- data.frame(
  row.names = rownames(new_obj),
  highly_variable = ifelse(rownames(new_obj) %in% VariableFeatures(new_obj),
    TRUE, FALSE
  )
)
sceasy::convertFormat(new_obj,
  from = "seurat", to = "anndata",
  main_layer = "counts",
  drop_single_values = FALSE,
  outFile = file.path(data_dir, "FL_rna_clustered.v00.h5ad")
)

# session info
Sys.Date()
sessionInfo()
