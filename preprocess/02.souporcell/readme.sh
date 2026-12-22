#!/usr/bin/bash

# Demultiplex the six pooled foetal-liver libraries with souporcell.
# Placeholder IDs: pools FLpool1 and FLpool3 are each two replicate libraries
# with the same set of donors (FLpoolN-A, FLpoolN-B), merged before souporcell;
# FLpool2 and FLpool4-A are single libraries, named by their library ID
# (as preprocess/04.qc/1.cell_filtering.R expects).

cr_dir=/work/home/data/cellranger-arc
merge_dir=/work/home/project/project1/souporcell/mergebams # work_dir of mergebams.sh
PPN=24

# prep common variants
mkdir -p ~/RefData/souporcell && cd ~/RefData/souporcell || exit 1
wget --load-cookies /tmp/cookies.txt "https://docs.google.com/uc?export=download&confirm=$(wget --quiet --save-cookies /tmp/cookies.txt --keep-session-cookies --no-check-certificate 'https://docs.google.com/uc?export=download&id=13aebUpEKrtjliyT9rYzRijtkNJVUk5F_' -O- | sed -rn 's/.*confirm=([0-9A-Za-z_]+).*/\1\n/p')&id=13aebUpEKrtjliyT9rYzRijtkNJVUk5F_" -O common_variants_grch38.vcf && rm -rf /tmp/cookies.txt
awk '{if($0 !~ /^#/) print "chr"$0; else print $0}' common_variants_grch38.vcf > common_variants_hg38.vcf
cd - || exit 1

# merge the GEX BAMs of replicate libraries with the same set of donors
bash mergebams.sh FLpool1 FLpool1-A FLpool1-B
bash mergebams.sh FLpool3 FLpool3-A FLpool3-B

# run souporcell; k is the number of donors pooled in the library
# merged replicate libraries
nohup bash souporcell2.sh -i "$merge_dir/FLpool1/out_bam.sorted.bam" -b "$merge_dir/FLpool1/out_barcodes.tsv.gz" -k 4 -t "$PPN" -o FLpool1 > FLpool1.log &
nohup bash souporcell2.sh -i "$merge_dir/FLpool3/out_bam.sorted.bam" -b "$merge_dir/FLpool3/out_barcodes.tsv.gz" -k 3 -t "$PPN" -o FLpool3 > FLpool3.log &
# single libraries
cr=cellranger-arc202_count_FLpool2_GRCh38-2020-A-2_0_0
nohup bash souporcell2.sh -i "$cr_dir/$cr/gex_possorted_bam.bam" -b "$cr_dir/$cr/filtered_feature_bc_matrix/barcodes.tsv.gz" -k 6 -t "$PPN" -o FLpool2 > FLpool2.log &
cr=cellranger-arc202_count_FLpool4-A_GRCh38-2020-A-2_0_0
nohup bash souporcell2.sh -i "$cr_dir/$cr/gex_possorted_bam.bam" -b "$cr_dir/$cr/filtered_feature_bc_matrix/barcodes.tsv.gz" -k 3 -t "$PPN" -o FLpool4-A > FLpool4-A.log &
wait

# keep the clusters of each pool (read by preprocess/04.qc/1.cell_filtering.R)
mkdir -p data
cp FLpool1/4/clusters.tsv data/FLpool1.tsv
cp FLpool2/6/clusters.tsv data/FLpool2.tsv
cp FLpool3/3/clusters.tsv data/FLpool3.tsv
cp FLpool4-A/3/clusters.tsv data/FLpool4-A.tsv
