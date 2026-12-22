#!/usr/bin/env Rscript

# run
# nohup Rscript code/07b.archr_callpeak_8to18.R > logs/07b.archr_callpeak_8to18.log &

# call peaks again on the PCW 8-18 subset (07a) and add the PeakMatrix
# that 07.ChromVAR_DMR.R uses

DOCNAME <- "archr_48FL.8to18"

library(BSgenome.Hsapiens.UCSC.hg38)
library(tidyverse)
library(ArchR)

# set up
set.seed(1)
# default number of threads
addArchRThreads(threads = 16)
# add a reference genome annotation for ArchR
addArchRGenome("hg38")
# chr prefix to exclude KI/GL scaffolds
addArchRChrPrefix(chrPrefix = TRUE)

# load
proj <- loadArchRProject(path = here::here("output", DOCNAME))
proj
table(proj$PCW, useNA = "ifany")

# addGroupCoverages
proj <- addGroupCoverages(ArchRProj = proj, groupBy = "celltype", force = TRUE)

# call peak
proj <- addReproduciblePeakSet(
  ArchRProj = proj,
  groupBy = "celltype",
  pathToMacs2 = "/work/home/bin/macs2",
  force = TRUE
)

# Add Peak Matrix
proj <- addPeakMatrix(proj, force = TRUE)
getAvailableMatrices(proj)

# save
saveArchRProject(ArchRProj = proj, load = FALSE)

Sys.Date()
sessionInfo()
