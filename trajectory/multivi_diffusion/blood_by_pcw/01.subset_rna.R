#!/usr/bin/env Rscript

# R432
# nohup Rscript 01.subset_rna.R > 01.subset_rna.log &

library(tidyverse)
library(Seurat)
library(SeuratWrappers)
library(harmony)
reticulate::use_condaenv("/work/home/software/anaconda3/envs/scanpy")
source("/work/DevM_analysis/utils/utils.R")

srat_raw <- readRDS("/work/DevM_analysis/01.annotation/11.subclustering/blood/data/FL_rna_clustered.v00.rds")

work_dir <- "/work/DevM_analysis/01.annotation/12.integration_per_pcw_blood"
data_dir <- file.path(work_dir, "data")

for (pcw in as.character(5:7)) {
  print(pcw)
  srat <- subset(srat_raw, subset = PCW == pcw)
  srat <- DietSeurat(srat, layers = c("counts", "data"))
  srat@meta.data <- droplevels(srat@meta.data)

  # HVGs per library, combined; MT genes removed
  srat_lst <- SplitObject(srat, split.by = "libraryID")
  srat_lst <- lapply(srat_lst, function(i) {
    i |>
      FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
  })
  HVGs <- SelectIntegrationFeatures(
    object.list = srat_lst,
    nfeatures = 3000
  )
  VariableFeatures(srat) <- grep(pattern = "MT-", x = HVGs, value = TRUE, invert = TRUE)

  srat <- srat |>
    ScaleData(features = VariableFeatures(srat), vars.to.regress = c("nCount_RNA", "nFeature_RNA")) |>
    RunPCA(features = VariableFeatures(srat), npcs = 100)

  ncomps <- ncomps_signi_pegasus(srat)
  srat@misc$ncomps <- ncomps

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
  saveRDS(srat, file = file.path(data_dir, paste0("PCW", pcw, "_rna.rds")))

  # h5ad with HVG flags for scanpy
  new_obj <- srat
  new_obj[["RNA"]]@meta.features <- data.frame(
    row.names = rownames(new_obj),
    highly_variable = ifelse(rownames(new_obj) %in% VariableFeatures(new_obj), TRUE, FALSE)
  )
  sceasy::convertFormat(new_obj,
    from = "seurat", to = "anndata",
    main_layer = "counts",
    drop_single_values = FALSE,
    outFile = file.path(data_dir, paste0("PCW", pcw, "_rna.h5ad"))
  )
}

Sys.Date()
sessionInfo()
