#!/usr/bin/env bash

# prep frag files
# usage: bash 05.prep_frag.sh celltype1 celltype2 ...

cells=("$@")

for cell in "${cells[@]}"
do

echo "$cell"
bash "frag_per_cell/$cell/$cell.prep_frag.sh"

done


