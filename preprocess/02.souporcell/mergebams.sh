#!/usr/bin/env bash

work_dir=/work/home/project/project1/souporcell/mergebams
PPN=24

# cr dir
cr_dir=/work/home/data/cellranger-arc

# Tools
tool_dir=/work/home/software

# usage: bash mergebams.sh <pool> <library A> <library B>
# merges the GEX BAMs of two replicate libraries with the same set of donors
pool=$1
sam1=$2; sam2=$3
cr1=cellranger-arc202_count_${sam1}_GRCh38-2020-A-2_0_0
cr2=cellranger-arc202_count_${sam2}_GRCh38-2020-A-2_0_0

# run
bams=$cr_dir/$cr1/gex_possorted_bam.bam,$cr_dir/$cr2/gex_possorted_bam.bam
barcodes=$cr_dir/$cr1/filtered_feature_bc_matrix/barcodes.tsv.gz,$cr_dir/$cr2/filtered_feature_bc_matrix/barcodes.tsv.gz
labels=${sam1}_,${sam2}_
outdir=$work_dir/$pool
if [ ! -d "$outdir" ]; then mkdir -p "$outdir"; fi
"$tool_dir/mergebams_linux" -i "$bams" -b "$barcodes" -l "$labels" -t "$PPN" -o "$outdir"

# sort bam
"$tool_dir/samtools/1.18/samtools" sort -@ "$PPN" -o "$outdir/out_bam.sorted.bam" "$outdir/out_bam.bam"
# build index
"$tool_dir/samtools/1.18/samtools" index -@ "$PPN" "$outdir/out_bam.sorted.bam"



