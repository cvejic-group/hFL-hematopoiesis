#!/usr/bin/env bash

# usage: bash 04.dedup.sh celltype1 celltype2 ...

cells=("$@")

for cell in "${cells[@]}"
do

echo "$cell"
bash "bam_per_cell/$cell/$cell.dedup.sh"

done


