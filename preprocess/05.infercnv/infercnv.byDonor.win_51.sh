#!/usr/bin/env bash

# usage: bash analysis/infercnv.byDonor.win_51.sh donor1 donor2 ...
# (a donor, or the library ID of a pooled library)
# nohup bash analysis/infercnv.byDonor.win_51.sh donor1 donor2 > analysis/infercnv.byDonor.win_51.log &

patients=("$@")

# ulimit
ulimit -s unlimited

for patient in "${patients[@]}"
do
  echo "$patient"
  Rscript analysis/infercnv.byDonor.win_51.R "$patient"
done

# collect results
out_dir="infercnv.byDonor.win_51"
mkdir "output/$out_dir/infercnv.byDonor.win_51"
for patient in "${patients[@]}"
do
  echo "$patient"
  cp "output/$out_dir/$patient/infercnv.pdf" "output/$out_dir/infercnv.byDonor.win_51/$patient.pdf"
done

