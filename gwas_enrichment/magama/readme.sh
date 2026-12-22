#!/usr/bin/env bash

# SNP p-values
for pheno in ra_finn ra_GCST90132223 dermatitiseczema_finn
do
  Rscript 00.prep_snpp.R $pheno
done

# gene annotation from NK peak-gene links
bash 01.prep_gene_annot.sh NK

# magma
bash 02.run_magma.sh NK ra_finn 331429
bash 02.run_magma.sh NK ra_GCST90132223 97173
bash 02.run_magma.sh NK dermatitiseczema_finn 500348

# significant genes and GO-BP: 02b.magma_analysis.Rmd
# plots: 03.magma_plot.Rmd
