#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S01_computeSDperCellType.py - SD of methylation across people, per cell type
============================================================================
For a list of CpG sites (one chr_pos per line), computes for each cell type
("Source Tissue - Cell type", as in S00) the standard deviation of beta values
across PEOPLE. Output is a wide table, one row per CpG, one column per cell type:

    chr_pos | <cell type 1> | <cell type 2> | ...

Rules:
  - a beta value with coverage < minCov is set to NA (same as S00)
  - if one person has several samples of the same cell type, they are
    averaged first, so each person counts once
  - SD is only computed if >= minPeople people have a value; otherwise NA

Why not use S00?  S00 writes one row per CpG x sample. For ~20M CpGs that is
billions of rows. Here we never write raw values: each cell type is processed
in memory and only its SD column is kept.

Usage
-----
python S01_computeSDperCellType.py \
    --cpg_list   /path/to/CpG_all.txt \
    --cpg_bed    /path/to/hg38/CpG.bed.gz \
    --beta_files "/path/to/betaFiles/GSM*.hg38.beta" \
    --meta       /path/to/SupTab1_Loyfer2023_amended.csv \
    --output     /path/to/SD_perCellType.tsv \
    --minCov 10 --minPeople 3

Memory: about (number of CpGs) x (number of cell types) x 4 bytes for the
result (20M x 46 -> ~3.7 GB), plus a few hundred MB per cell type.

Author: Alice Balard
"""

import sys
import glob
import argparse
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, "/SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep")
from cpg_utils import load_cpg_names_from_bed, build_sample_to_path_map

# ──────────────────────────────────────────────
#  Arguments (same names and defaults as S00)
# ──────────────────────────────────────────────
parser = argparse.ArgumentParser(description="SD of methylation across people, per cell type.")
parser.add_argument("--cpg_list",       required=True, help="One CpG per line, chr_pos format.")
parser.add_argument("--cpg_bed",        required=True, help="CpG BED reference (.bed or .bed.gz).")
parser.add_argument("--beta_files",     required=True, help="Glob pattern for .beta files.")
parser.add_argument("--meta",           required=True, help="Metadata CSV.")
parser.add_argument("--output",         required=True, help="Output TSV path.")
parser.add_argument("--minCov",         type=int, default=10, help="Min coverage (default 10).")
parser.add_argument("--minPeople",      type=int, default=3,  help="Min people per SD (default 3).")
parser.add_argument("--id_pattern",     default=r"-([A-Za-z0-9_]+)\.hg38\.beta$")
parser.add_argument("--sample_col",     default="Sample name")
parser.add_argument("--patient_col",    default="PatientID")
parser.add_argument("--tissue_col",     default="Source Tissue")
parser.add_argument("--cell_col",       default="Cell type")
parser.add_argument("--id_sep",         default="-")
args = parser.parse_args()

# ──────────────────────────────────────────────
#  1. Target CpGs -> row index in the .beta files
# ──────────────────────────────────────────────
with open(args.cpg_list) as f:
    target_cpgs = [l.strip() for l in f if l.strip() and not l.startswith("#")]
print(f"Target CpGs: {len(target_cpgs):,}")

cpg_index = {name: i for i, name in enumerate(load_cpg_names_from_bed(args.cpg_bed))}

# Keep the input order. CpGs absent from the reference get index -1 (-> NA in output).
idx = np.array([cpg_index.get(c, -1) for c in target_cpgs], dtype=np.int64)
found = idx >= 0
print(f"Matched {found.sum():,} / {len(target_cpgs):,} CpGs.")
del cpg_index  # big dict, no longer needed

# ──────────────────────────────────────────────
#  2. Samples: path, person and cell type
# ──────────────────────────────────────────────
sample_to_path = build_sample_to_path_map(sorted(glob.glob(args.beta_files)),
                                          id_pattern=args.id_pattern)

meta = pd.read_csv(args.meta)
# Same short ID and cell type label as in S00
meta["_short_id"] = meta[args.sample_col].astype(str).str.split(args.id_sep).str[-1]
meta["_tissue_cell"] = meta[args.tissue_col].astype(str) + " - " + meta[args.cell_col].astype(str)

# cell type -> person -> list of beta file paths
groups = defaultdict(lambda: defaultdict(list))
for _, row in meta.iterrows():
    path = sample_to_path.get(row["_short_id"])
    if path is not None:
        groups[row["_tissue_cell"]][row[args.patient_col]].append(path)

cell_types = sorted(groups)
print(f"Cell types: {len(cell_types)}")

# ──────────────────────────────────────────────
#  3. Helper: beta values of one sample at the target CpGs
# ──────────────────────────────────────────────
def read_beta(path):
    """Return beta values (float32) for the target CpGs; NA if coverage < minCov."""
    # A .beta file is a flat uint8 array: (methylated reads, total reads) per CpG.
    # It is small (~56 MB), so reading it whole is faster than a memmap here.
    mm = np.fromfile(path, dtype=np.uint8).reshape(-1, 2)
    out = np.full(len(idx), np.nan, dtype=np.float32)
    meth = mm[idx[found], 0].astype(np.float32)
    cov = mm[idx[found], 1].astype(np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        out[found] = np.where(cov >= args.minCov, meth / cov, np.nan)
    return out

# ──────────────────────────────────────────────
#  4. SD across people, one cell type at a time
# ──────────────────────────────────────────────
sd_matrix = np.full((len(idx), len(cell_types)), np.nan, dtype=np.float32)

for j, ct in enumerate(cell_types):
    people = groups[ct]
    print(f"  [{j+1}/{len(cell_types)}] {ct}: {len(people)} people")
    if len(people) < args.minPeople:
        continue  # can never reach minPeople: column stays NA

    # One vector per person (mean of their samples if they have several)
    per_person = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)  # all-NA means
        for paths in people.values():
            per_person.append(np.nanmean(np.vstack([read_beta(p) for p in paths]), axis=0))

        m = np.vstack(per_person)                      # people x CpGs
        n_people = np.sum(~np.isnan(m), axis=0)        # people with data, per CpG
        sd = np.nanstd(m, axis=0, ddof=1)              # sample SD across people
    sd[n_people < args.minPeople] = np.nan
    sd_matrix[:, j] = sd

# ──────────────────────────────────────────────
#  5. Write output in chunks (avoids one giant DataFrame)
# ──────────────────────────────────────────────
print(f"Writing {args.output} ...")
chunk = 1_000_000
for start in range(0, len(idx), chunk):
    end = min(start + chunk, len(idx))
    df = pd.DataFrame(sd_matrix[start:end], columns=cell_types)
    df.insert(0, "chr_pos", target_cpgs[start:end])
    df.to_csv(args.output, sep="\t", index=False, na_rep="NA", float_format="%.4f",
              mode="w" if start == 0 else "a", header=(start == 0))

print("Done!")
