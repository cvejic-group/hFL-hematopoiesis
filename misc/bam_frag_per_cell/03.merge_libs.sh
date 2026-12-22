#!/usr/bin/env bash

# usage: bash 03.merge_libs.sh celltype1 celltype2 ...

cells=("$@")

for cell in "${cells[@]}"
do

echo "$cell"
bash "bam_per_cell/$cell/$cell.sh" > "bam_per_cell/$cell/$cell.log" 2>&1

done


