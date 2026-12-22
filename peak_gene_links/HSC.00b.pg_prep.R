#!/usr/bin/env Rscript

# R432

library(tidyverse)
library(Seurat)

DOCNAME <- "HSC.pg_prep"
dir.create(here::here("output", DOCNAME), showWarnings = FALSE)

mdata <- qs::qread(here::here("output", "HSC.metacell", "mc_mdata.qs")) |>
  mutate(PCWsca = as.numeric(scale(as.integer(as.character(PCW))))) |>
  droplevels() |>
  as.data.frame()

# genes with >= 1 count in > 1% of cells
gm <- qs::qread(here::here("output", "HSC.metacell", "mc_gm_scale.qs"))
stopifnot(all(colnames(gm) == mdata$mc_group))

# peaks with >= 1 count in > 5% of cells
pm <- qs::qread(here::here("output", "HSC.metacell", "mc_pm_scale.qs"))
stopifnot(all(colnames(pm) == mdata$mc_group))

# gene-peak pairs within the gene body +/- 500 kb, split into nbatch batches
CreatePeakToGeneList <- function(gm = NULL, pm = NULL,
                                 nbatch = NULL,
                                 genebed = "~/RefData/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/GeneBody_500kb_margin.bed",
                                 tmpfile = "./temporary_atac_peak.bed",
                                 intersectedfile = "./temporary_atac_peak_intersected.bed.gz") {
  peaknames <- rownames(pm)
  peak_bed <- data.frame(
    chr = str_split_fixed(peaknames, "-", 3)[, 1],
    start = str_split_fixed(peaknames, "-", 3)[, 2],
    end = str_split_fixed(peaknames, "-", 3)[, 3],
    peak = peaknames
  )
  write.table(peak_bed, tmpfile, quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
  system(paste("~/bin/bedtools intersect -a", genebed, "-b ", tmpfile, " -wa -wb -loj | gzip -c >", intersectedfile))
  system(paste("rm ", tmpfile))
  d <- data.table::fread(intersectedfile, sep = "\t")
  system(paste("rm ", intersectedfile))
  d <- data.frame(d)
  d <- d[d$V5 != ".", ]

  cis.g2p <- d[c("V4", "V8")]
  colnames(cis.g2p) <- c("gene", "peak")
  cis.g2p <- cis.g2p[cis.g2p$gene %in% rownames(gm), ]
  print(dim(cis.g2p))

  cis.g2p$index <- seq_len(nrow(cis.g2p))
  cis.g2p$batch_index <- Hmisc::cut2(cis.g2p$index, g = nbatch, levels.mean = TRUE)
  cis.g2p_list <- split(cis.g2p, f = cis.g2p$batch_index)
  cis.g2p_list <- lapply(cis.g2p_list, function(x) x[(names(x) %in% c("peak", "gene"))])
  names(cis.g2p_list) <- seq_along(cis.g2p_list)
  cis.g2p_list
}
cis.g2p_list <- CreatePeakToGeneList(gm = gm, pm = pm, nbatch = 500)

qs::qsave(mdata, here::here("output", DOCNAME, "mdata.qs"))
qs::qsave(gm, here::here("output", DOCNAME, "gm.qs"))
qs::qsave(pm, here::here("output", DOCNAME, "pm.qs"))
qs::qsave(cis.g2p_list, here::here("output", DOCNAME, "cis.g2p_list.qs"))

# input of HSC.01.getPG.sh and HSC.02.getDevDiffPG.sh
obj_lst <- list(
  mdata = mdata,
  rna = gm,
  atac = pm,
  link_lst = cis.g2p_list
)
qs::qsave(obj_lst, here::here("output", DOCNAME, "obj_lst.qs"))

sessionInfo()
Sys.Date()
