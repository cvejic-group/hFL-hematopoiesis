#!/usr/bin/env Rscript

# run
# nohup Rscript code/07a.archr_subset_8to18.R > logs/07a.archr_subset_8to18.log &

# PCW 8-18 subset of the main ArchR project, used by 07b (peak calling) and
# 07.ChromVAR_DMR.R

DOCNAME <- "archr_48FL.8to18"
dir.create(
  here::here("output", DOCNAME),
  recursive = TRUE, showWarnings = FALSE
)

library(BSgenome.Hsapiens.UCSC.hg38)
library(tidyverse)
library(ArchR)

# set up
set.seed(1)
# default number of threads
addArchRThreads(threads = 12)
# add a reference genome annotation for ArchR
addArchRGenome("hg38")
# chr prefix to exclude KI/GL scaffolds
addArchRChrPrefix(chrPrefix = TRUE)

# load
# archr_48FL.slim: copy of the main project (archr_48FL) with only the project
# rds, Annotations, ArrowFiles, ImputeWeights and LSI folders, for subsetting
proj <- loadArchRProject(path = here::here("output", "archr_48FL.slim"))
proj

# sub pcw 8 to 18
cell_index <- BiocGenerics::which(proj$PCW %in% as.character(c(8:18)))
target_cells <- proj$cellNames[cell_index]
proj_sub <- subsetArchRProject(
  ArchRProj = proj, cells = target_cells, dropCells = TRUE,
  outputDirectory = here::here("output", DOCNAME), force = TRUE
)
saveArchRProject(ArchRProj = proj_sub, load = FALSE)


sessionInfo()
Sys.Date()
