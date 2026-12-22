#!/usr/bin/env Rscript

# R432

DOCNAME <- "HSC.metacell_subcluster"
dir.create(here::here("output", DOCNAME), showWarnings = FALSE)

library(tidyverse)
library(glue)
library(Seurat)

# metacell groups from 13a.get_mc_bySample.py
df_mc <- do.call(rbind, lapply(0:4, function(x) {
  read_csv(file.path("/work/home/project/project1/E2G/metacell", glue("hsc-{x}_mc_bySample.csv")))
}))

pm <- qs::qread(here::here("output", "HSC.metacell", "pm.qs"))

# peaks with >= 1 count in > 5% of HSCs, as in the whole-HSC analysis
flag_1_5 <- qs::qread(here::here("output", "HSC.metacell", "hsc_peak.flag_1_5.qs"))
stopifnot(all(names(flag_1_5) == rownames(pm)))

mdata <- qs::qread(here::here("output", "HSC.metacell", "mdata.qs")) |>
  rownames_to_column("barcode") |>
  dplyr::select(-mc_group) |>
  left_join(df_mc, by = "barcode")

# cells of samples skipped in 13a (<= 30 cells per subcluster) have no metacell
sum(is.na(mdata$mc_group))
mdata <- mdata |>
  filter(!is.na(mc_group)) |>
  column_to_rownames("barcode")

pm <- pm[flag_1_5, rownames(mdata)]

for (i in 0:4) {
  ct <- paste0("HSC-", i)
  print(ct)
  mdata_sub <- mdata |>
    filter(celltype == ct)
  pm_sub <- pm[, rownames(mdata_sub)]

  mc_mdata <- mdata_sub |>
    rownames_to_column("barcode") |>
    group_by(mc_group) |>
    reframe(
      m_umi = log(mean(nCount_RNA)),
      m_gene = log(mean(nFeature_RNA)),
      m_mt = mean(percent.mt),
      m_rb = mean(percent.rb),
      m_frag = log(mean(nFrags)),
      libraryID = unique(libraryID),
      donorID = unique(donorID),
      sampleID = unique(sampleID),
      Sex = unique(Sex),
      PCW = unique(PCW),
      Batch = unique(Batch)
    ) |>
    droplevels() |>
    as.data.frame()

  # sum counts per metacell
  cut_mat <- sapply(unique(mdata_sub$mc_group), function(g) as.numeric(mdata_sub$mc_group == g))
  cut_mat <- Matrix::Matrix(cut_mat, sparse = TRUE)
  mc_pm <- pm_sub %*% cut_mat
  mc_pm <- mc_pm[, mc_mdata$mc_group]

  qs::qsave(pm_sub, file = here::here("output", DOCNAME, glue("{ct}.pm.qs")))
  qs::qsave(mdata_sub, file = here::here("output", DOCNAME, glue("{ct}.mdata.qs")))

  srat <- CreateSeuratObject(counts = mc_pm)
  srat <- NormalizeData(srat)
  srat <- ScaleData(srat, features = rownames(srat))
  mc_pm_scale <- GetAssayData(srat, layer = "scale.data")
  qs::qsave(mc_pm_scale, file = here::here("output", DOCNAME, glue("{ct}.mc_pm_scale.qs")))
  qs::qsave(mc_mdata, file = here::here("output", DOCNAME, glue("{ct}.mc_mdata.qs")))
}

sessionInfo()
Sys.Date()
