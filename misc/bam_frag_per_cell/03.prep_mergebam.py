#!/usr/bin/env python

"""Write one bash script per cell type that merges its per-library BAM files.

Each script merges the BAM files that sinto wrote per library and cell type
(02.filterbarcodes.sh) with mergebams, which prefixes the cell barcodes with
`<library>_`, then sorts and indexes the result: once over all libraries and
once per PCW. A library is merged for a cell type only if sinto wrote a BAM
file for it, i.e. the library has cells of that type. The scripts are run by
03.merge_libs.sh.

The samplesheet (columns `library` and `PCW`, see libraries.example.csv)
lists every library of bam_per_lib, in merge order (the order of the library
loop in 02.filterbarcodes.sh), with its PCW: the one PCW per library of the
cell metadata that 01.prep_cells.R reads (FL_wnn_cellmeta.v01.csv), not the
per-donor PCW of later versions. A library without a single PCW (`Missing`:
pooled donors of different PCWs) is merged only into the all-PCW file.
"""

# %-formatting keeps the bash ${...} in the templates as written
# ruff: noqa: UP031

import os
import sys
from typing import TextIO

import pandas as pd

PCWS = [str(i) for i in range(5, 19)]


def header_info(file_h: TextIO, workdir: str, ppn: int, cell: str) -> None:
    """Write the script header: work dir, threads, cell type and tools."""
    str2print = """#!/usr/bin/env bash

# WORK DIR
WORKDIR=%s

# PPN
PPN=%s

# cell
cell=%s

# tools
TOOLDIR=$HOME/software
path2samtools=$TOOLDIR/samtools/1.18/samtools

# out dir
outdir=$WORKDIR/bam_per_cell/$cell
""" % (workdir, ppn, cell)
    file_h.write(str2print)


def merge(file_h: TextIO, bams: str, labels: str) -> None:
    """Write the merge of all libraries of the cell type."""
    str2print = """
# bams
bams=%s
labels=%s

# merge
$TOOLDIR/mergebams_linux -i $bams -l $labels -t $PPN -o $outdir
mv $outdir/out_bam.bam $outdir/${cell}.bam
$path2samtools sort -@ $PPN -o $outdir/${cell}.sorted.bam $outdir/${cell}.bam
$path2samtools index -@ $PPN $outdir/${cell}.sorted.bam
rm $outdir/${cell}.bam
""" % (bams, labels)
    file_h.write(str2print)


def merge_pcw(file_h: TextIO, pcw: str, bams: str, labels: str) -> None:
    """Write the merge of the libraries of one PCW."""
    str2print = """
pcw=%s
bams=%s
labels=%s
# merge
$TOOLDIR/mergebams_linux -i $bams -l $labels -t $PPN -o $outdir
mv $outdir/out_bam.bam $outdir/${cell}_PCW${pcw}.bam
$path2samtools sort -@ $PPN -o $outdir/${cell}_PCW${pcw}.sorted.bam $outdir/${cell}_PCW${pcw}.bam
$path2samtools index -@ $PPN $outdir/${cell}_PCW${pcw}.sorted.bam
rm $outdir/${cell}_PCW${pcw}.bam

""" % (pcw, bams, labels)
    file_h.write(str2print)


def bam_lists(libraries: list[str], cell: str) -> tuple[str, str]:
    """Return the comma-separated BAM paths and barcode prefixes for mergebams."""
    bams = ",".join(f"$WORKDIR/bam_per_lib/{lib}/{cell}.bam" for lib in libraries)
    labels = ",".join(f"{lib}_" for lib in libraries)
    return bams, labels


def read_samplesheet(path: str, bam_dir: str) -> pd.DataFrame:
    """Read the library samplesheet and check it against the library folders.

    Args:
        path: CSV file with the columns `library` and `PCW`.
        bam_dir: Folder with one sub-folder per library (sinto output).

    Returns:
        The samplesheet, one row per library, in merge order.
    """
    libraries = pd.read_csv(path, dtype=str, keep_default_na=False)
    missing_columns = {"library", "PCW"} - set(libraries.columns)
    if missing_columns:
        sys.exit(f"{path}: missing column(s) {sorted(missing_columns)}")
    duplicated = libraries.loc[libraries["library"].duplicated(), "library"]
    if not duplicated.empty:
        sys.exit(f"{path}: duplicated libraries {duplicated.tolist()}")
    bad_pcw = libraries.loc[~libraries["PCW"].isin([*PCWS, "Missing"])]
    if not bad_pcw.empty:
        sys.exit(
            f"{path}: PCW must be 5 to 18 or Missing; found "
            f"{dict(zip(bad_pcw['library'], bad_pcw['PCW'], strict=True))}"
        )
    folders = {
        name
        for name in os.listdir(bam_dir)
        if os.path.isdir(f"{bam_dir}/{name}") and not name.startswith(".")
    }
    without_folder = sorted(set(libraries["library"]) - folders)
    if without_folder:
        sys.exit(f"{path}: no folder in {bam_dir} for {without_folder}")
    not_listed = sorted(folders - set(libraries["library"]))
    if not_listed:
        sys.exit(f"{path}: libraries in {bam_dir} not listed: {not_listed}")
    all_pcw_only = libraries.loc[libraries["PCW"] == "Missing", "library"]
    if not all_pcw_only.empty:
        print(
            f"merged only into the all-PCW files: {all_pcw_only.tolist()}",
            file=sys.stderr,
        )
    return libraries


def run() -> None:
    """Write the merge script of each cell type."""
    workdir = "/work/home/project/project1/sinto"
    outdir = f"{workdir}/bam_per_cell"
    samplesheet = f"{workdir}/libraries.csv"
    PPN = 24
    # cells
    cells = ["HSC", "GP", "Granulocyte",
             "MEMP-t", "MEMP", "MEP", "MEMP-Mast-Ery", "MEMP-Ery", "Early-Ery", "Late-Ery",
             "MEMP-MK", "MK", "MastP-t", "MastP", "Mast",
             "MDP", "Monocyte", "Kupffer", "cDC1", "cDC2", "pDC", "ASDC",
             "LMP", "LP", "Cycling-LP", "PreProB", "ProB-1", "ProB-2", "Large-PreB", "Small-PreB", "IM-B",
             "NK", "ILCP", "T",
             "Hepatocyte", "Endothelia"]  # fmt: skip
    libraries = read_samplesheet(samplesheet, f"{workdir}/bam_per_lib")
    library_pcw = dict(zip(libraries["library"], libraries["PCW"], strict=True))
    # libraries with cells of each type (sinto wrote a BAM file), in
    # samplesheet order; check all cell types before writing any script
    cell_libraries_by_cell = {
        cell: [
            lib
            for lib in libraries["library"]
            if os.path.exists(f"{workdir}/bam_per_lib/{lib}/{cell}.bam")
        ]
        for cell in cells
    }
    no_bam = [cell for cell, libs in cell_libraries_by_cell.items() if not libs]
    if no_bam:
        sys.exit(f"no per-library BAM file in {workdir}/bam_per_lib for {no_bam}")
    for cell, cell_libraries in cell_libraries_by_cell.items():
        os.makedirs(f"{outdir}/{cell}", exist_ok=True)
        with open(f"{outdir}/{cell}/{cell}.sh", "w") as file_h:
            header_info(file_h, workdir, PPN, cell)
            merge(file_h, *bam_lists(cell_libraries, cell))
            # per pcw
            for pcw in PCWS:
                pcw_libraries = [
                    lib for lib in cell_libraries if library_pcw[lib] == pcw
                ]
                if pcw_libraries:
                    merge_pcw(file_h, pcw, *bam_lists(pcw_libraries, cell))


if __name__ == "__main__":
    run()
