#!/usr/bin/env bash

# usage: bash cellranger-arc.sh <dataset> <sample>
# run once per library; the per-library libraries.csv is made from
# dummy_libraries.csv (template in this folder) by replacing SAMPLE (the
# server template held one library's name in its place).
# outs/ of the FL runs were then copied, renamed to their library IDs, to
# /work/home/data/cellranger-arc/cellranger-arc202_count_<library>_GRCh38-2020-A-2_0_0,
# the folders the souporcell and scDblFinder scripts read.
# This script ran 10 of the FL libraries; the others were run by the
# sequencing facility with the same Cell Ranger ARC version (2.0.2) and
# reference (GRCh38-2020-A-2.0.0).

set -euo pipefail

# WORK DIR
WORKDIR=/work/home/Data_processing

# PPN
PPN=18

# dataset and sample
dataset=$1
sample=$2

# Anno
ANNODIR=/work/home/RefData

# tools dir
TOOLDIR=/work/home/software

# out (cellranger-arc wants to create the folder itself)
outdir=$WORKDIR/cellranger-arc/$dataset
if [ ! -d "$outdir" ]; then mkdir -p "$outdir"; fi

# generate a library csv
libraries=$WORKDIR/sh/$dataset/cellranger-arc-libraries/${sample}_libraries.csv
sed "s/SAMPLE/${sample}/g" "$WORKDIR/sh/$dataset/cellranger-arc-libraries/dummy_libraries.csv" >"$libraries"

# count
cd "$outdir"
"$TOOLDIR/cellranger-arc-2.0.2/cellranger-arc" count --reference="$ANNODIR/refdata-cellranger-arc-GRCh38-2020-A-2.0.0" --localcores=$PPN --id="${sample}" --libraries="$libraries"
