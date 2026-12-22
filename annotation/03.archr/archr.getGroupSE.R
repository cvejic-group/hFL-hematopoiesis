#!/usr/bin/env Rscript

# run
# nohup Rscript code/archr.getGroupSE.R > logs/archr.getGroupSE.log &

DOCNAME <- "archr_48FL.blood"
# dirs
archr_dir <- here::here("output", DOCNAME)
se_dir <- file.path(archr_dir, "GroupSE")
dir.create(se_dir, showWarnings = FALSE, recursive = TRUE)

library(BSgenome.Hsapiens.UCSC.hg38)
library(tidyverse)
library(ArchR)

# set up
set.seed(1)
# default number of threads
addArchRThreads(threads = 4)
# add a reference genome annotation for ArchR
addArchRGenome("hg38")
# chr prefix to exclude KI/GL scaffolds
addArchRChrPrefix(chrPrefix = TRUE)

# load
proj <- loadArchRProject(path = here::here("output", DOCNAME))
proj

# group by sample
se <- getGroupSE(ArchRProj = proj, useMatrix = "PeakMatrix", groupBy = "sampleID", divideN = FALSE, scaleTo = NULL)
saveRDS(se, file = file.path(se_dir, "PeakMatrix.PB_sampleID.rds"))

# get fraction of open of each peak
arrow_files <- getArrowFiles(proj)
peak_counts_list <- list()
# Loop through Arrow files
for (af in arrow_files) {
  # Read the sparse PeakMatrix for this Arrow file
  peak_data <- getMatrixFromArrow(
    ArrowFile = af,
    useMatrix = "PeakMatrix",
    binarize = TRUE # Only care about presence/absence
  )
  peak_counts <- Matrix::rowSums(assay(peak_data) > 0)
  peak_counts_list[[af]] <- peak_counts
}

combined_peak_counts <- Reduce("+", peak_counts_list)

peak_fraction <- combined_peak_counts / nCells(proj)
# getMatrixFromArrow/getGroupSE peak order: chr1, chr10, ... (not proj@peakSet)
peak_info <- rowData(se)
peak_name <- paste(
  as.character(peak_info$seqnames), peak_info$start, peak_info$end,
  sep = "-"
)
write_csv(
  data.frame(Peak = peak_name, Fraction = peak_fraction),
  file = file.path(se_dir, "PeakFractionInCells.tsv")
)

sessionInfo()
Sys.Date()
