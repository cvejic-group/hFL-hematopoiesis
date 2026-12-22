#!/usr/bin/env Rscript
# Rscript 00.prep_snpp.R <pheno>

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
pheno <- args[1]

work_dir <- "~/project/project1/gwas/MAGMA_cCRE"
data_dir <- "/work/DevM_analysis/data/gwas_results/MungeSumstats_GRCh37"
out_dir <- file.path(work_dir, "snpp")

dt <- fread(file = file.path(data_dir, paste0(pheno, ".tsv.gz")))
keep_cols <- c("SNP", "P")
dt[, setdiff(names(dt), keep_cols) := NULL]
fwrite(dt, file = file.path(out_dir, paste0(pheno, ".tsv")), sep = "\t", quote = FALSE, col.names = FALSE)
