#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
computeSDperCellType.py - SD percentile across samples, per cell type
=========================================================================
For a list of CpG sites (one chr_pos per line):
  1. computes, for each cell type ("Source Tissue - Cell type", as in S00),
     the standard deviation (SD) of beta values across SAMPLES;
  2. keeps only cell types with >= minSamples samples (others would be all NA);
  3. converts each SD into a percentile WITHIN its cell type, i.e. the % of
     CpGs with SD <= this one (same as ecdf(x)(x) * 100 in R; NA stays NA),
     rounded DOWN to a whole number (0-100);
  4. writes the percentile table for all CpGs:

    chr_pos | <cell type 1> | <cell type 2> | ...

Rules:
  - every .beta file is one sample; samples from the same person are NOT
    merged (each counts separately)
  - a beta value with coverage < minCov is set to NA (same as S00)
  - SD is only computed if >= minSamples samples have a value; otherwise NA
  - percentiles are rounded DOWN to whole numbers, so "pct >= 99" in R is
    exactly "SD in the top 1%" (a CpG at 98.7 becomes 98, never 99).
    Whole numbers keep the file small and load as integers in R
    (half the memory of decimals).

Matching beta files to metadata
-------------------------------
Each file is matched on its SHORT sample ID (the part after the last "-",
e.g. Z0000042S), because full names can differ between the file and the
metadata ("Thyroid-Epithelial-..." vs "Thyroid-Epithelium-...").
Unlike S00, files sharing a short ID are all kept. If a short ID belongs to
metadata rows of different cell types, the row whose full name best matches
the file name wins. A file is only skipped if it matches no row, or if it
still cannot be assigned to a single cell type (both are listed in the log).

Usage
-----
python S01_computeSDperCellType.py \
    --cpg_list   /path/to/CpG_all.txt \
    --cpg_bed    /path/to/hg38/CpG.bed.gz \
    --beta_files "/path/to/betaFiles/GSM*.hg38.beta" \
    --meta       /path/to/SupTab1_Loyfer2023_amended.csv \
    --output     /path/to/pctSD_perCellType.tsv \
    --minCov 10 --minSamples 3

Memory: about (number of CpGs) x (number of kept cell types) x 4 bytes
(20M x 46 -> ~3.7 GB), plus a few hundred MB per cell type.

Author: Alice Balard
"""

import os
import sys
import glob
import argparse
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, "/SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep")
from cpg_utils import load_cpg_names_from_bed

# ──────────────────────────────────────────────
#  Arguments
# ──────────────────────────────────────────────
parser = argparse.ArgumentParser(description="SD percentile across samples, per cell type.")
parser.add_argument("--cpg_list",   required=True, help="All CpGs (one chr_pos per line). Percentiles are computed against these.")
parser.add_argument("--cpg_bed",    required=True, help="CpG BED reference (.bed or .bed.gz).")
parser.add_argument("--beta_files", required=True, help="Glob pattern for .beta files.")
parser.add_argument("--meta",       required=True, help="Metadata CSV.")
parser.add_argument("--output",     required=True, help="Output TSV path (SD percentiles).")
parser.add_argument("--minCov",     type=int, default=10, help="Min coverage (default 10).")
parser.add_argument("--minSamples", type=int, default=3,  help="Min samples per SD (default 3).")
parser.add_argument("--sample_col", default="Sample name")
parser.add_argument("--tissue_col", default="Source Tissue")
parser.add_argument("--cell_col",   default="Cell type")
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
#  2. Beta files -> cell type (one file = one sample)
# ──────────────────────────────────────────────
beta_files = sorted(glob.glob(args.beta_files))
if not beta_files:
    raise FileNotFoundError(f"No beta files matched: {args.beta_files}")
print(f"Beta files: {len(beta_files):,}")

meta = pd.read_csv(args.meta)
meta["_name"] = meta[args.sample_col].astype(str)
meta["_short_id"] = meta["_name"].str.split("-").str[-1]          # e.g. Z0000042S
meta["_tissue_cell"] = meta[args.tissue_col].astype(str) + " - " + meta[args.cell_col].astype(str)

def file_sample_name(path):
    """GSM5652264_Thyroid-Epithelial-Z0000042S.hg38.beta -> Thyroid-Epithelial-Z0000042S"""
    base = os.path.basename(path).replace(".hg38.beta", "")
    return base.split("_", 1)[1] if "_" in base else base

groups = defaultdict(list)   # cell type -> list of beta file paths
unmatched, ambiguous = [], []
for path in beta_files:
    fname = file_sample_name(path)
    short_id = fname.split("-")[-1]

    # Match on the short ID (the full names can differ, e.g. the metadata says
    # "Thyroid-Epithelium-Z0000042S" but the file says "Thyroid-Epithelial-Z0000042S")
    cand = meta[meta["_short_id"] == short_id]
    if cand.empty:
        unmatched.append(os.path.basename(path))
        continue

    # Several metadata rows with this short ID: keep the one whose full name is
    # most similar to the file name (longest common start)
    if cand["_tissue_cell"].nunique() > 1:
        common = cand["_name"].apply(lambda n: len(os.path.commonprefix([n, fname])))
        cand = cand[common == common.max()]
    if cand["_tissue_cell"].nunique() > 1:
        ambiguous.append(f"{os.path.basename(path)} -> {sorted(cand['_tissue_cell'].unique())}")
        continue

    # Every file is kept, even if another file has the same short ID
    groups[cand["_tissue_cell"].iloc[0]].append(path)

print(f"Matched {sum(len(v) for v in groups.values()):,} / {len(beta_files):,} beta files to a cell type.")
for label, items in [("No metadata match", unmatched), ("Several cell types", ambiguous)]:
    if items:
        print(f"  {label} ({len(items)}), skipped:")
        for x in items:
            print(f"    {x}")

# Keep only cell types with enough samples: the others would give an all-NA column
all_cell_types = sorted(groups)
cell_types = [ct for ct in all_cell_types if len(groups[ct]) >= args.minSamples]
print(f"Cell types: {len(all_cell_types)} in total, "
      f"{len(cell_types)} with >= {args.minSamples} samples (kept)")
for ct in all_cell_types:
    flag = "kept" if ct in cell_types else "dropped"
    print(f"  {ct}: {len(groups[ct])} samples ({flag})")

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
#  4. Helper: SD -> percentile within one cell type
# ──────────────────────────────────────────────
def to_percentile(x):
    """% of non-NA values <= each value (= R's ecdf(x)(x) * 100), rounded down
    to a whole number. NA stays NA."""
    pct = np.full(len(x), np.nan, dtype=np.float64)
    ok = ~np.isnan(x)
    if ok.sum() == 0:
        return pct
    sorted_x = np.sort(x[ok])
    # side="right" counts values <= x, so ties all get the highest rank (like ecdf)
    pct[ok] = np.searchsorted(sorted_x, x[ok], side="right") / ok.sum() * 100
    # Round DOWN to a whole number, so a value just below a threshold
    # (e.g. 98.99) can never be rounded up to 99
    return np.floor(pct)

# ──────────────────────────────────────────────
#  5. SD across samples, then percentile, one cell type at a time
# ──────────────────────────────────────────────
pct_matrix = np.full((len(idx), len(cell_types)), np.nan, dtype=np.float32)

for j, ct in enumerate(cell_types):
    paths = groups[ct]
    print(f"  [{j+1}/{len(cell_types)}] {ct}: {len(paths)} samples")

    m = np.vstack([read_beta(p) for p in paths])      # samples x CpGs
    n_samples = np.sum(~np.isnan(m), axis=0)          # samples with data, per CpG
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)  # CpGs with < 2 values
        sd = np.nanstd(m, axis=0, ddof=1)             # sample SD across samples
    del m
    sd[n_samples < args.minSamples] = np.nan

    # Percentile against ALL target CpGs
    pct_matrix[:, j] = to_percentile(sd)

# ──────────────────────────────────────────────
#  6. Write output in chunks (avoids one giant DataFrame)
# ──────────────────────────────────────────────
print(f"Writing {args.output} ...")
chunk = 1_000_000
for start in range(0, len(target_cpgs), chunk):
    end = min(start + chunk, len(target_cpgs))
    df = pd.DataFrame(pct_matrix[start:end], columns=cell_types)
    df.insert(0, "chr_pos", target_cpgs[start:end])
    # "%.0f": whole numbers without decimals, so R's fread reads them as integers
    df.to_csv(args.output, sep="\t", index=False, na_rep="NA", float_format="%.0f",
              mode="w" if start == 0 else "a", header=(start == 0))

print("Done!")


##  [1/46] Abdominal Subcut. - Adipocytes: 3 samples
##   [2/46] Bladder - Epithelium: 5 samples
##   [3/46] Blood - B cells: 3 samples
##   [4/46] Blood - Granulocytes: 3 samples
##   [5/46] Blood - Monocytes: 3 samples
##   [6/46] Blood - NK: 3 samples
##   [7/46] Blood - T central memory CD4: 3 samples
##   [8/46] Blood - T cytotoxic (CD8+) cells: 3 samples
##   [9/46] Blood - T effector cell CD8: 3 samples
##   [10/46] Blood - T effector memory CD4: 3 samples
##   [11/46] Blood - T helper(CD4+) cells: 3 samples
##   [12/46] Bone marrow - Erythrocyte progenitors: 3 samples
##   [13/46] Brain - Neuronal: 10 samples
##   [14/46] Brain - Oligodendrocytes: 4 samples
##   [15/46] Breast - Basal epithelial: 4 samples
##   [16/46] Breast - Luminal epithelial: 3 samples
##   [17/46] Colon - Endocrine: 3 samples
##   [18/46] Colon - Epithelium: 5 samples
##   [19/46] Endometrium - Epithelium: 3 samples
##   [20/46] Fallopien tubes - Epithelium: 3 samples
##   [21/46] Gastric antrum - Epithelium: 3 samples
##   [22/46] Gastric body - Epithelium: 3 samples
##   [23/46] Gastric fundus - Epithelium: 3 samples
##   [24/46] Heart - Cardiomyocyte: 4 samples
##   [25/46] Heart - Fibroblast: 4 samples
##   [26/46] Kidney glomerular - Endothelium: 3 samples
##   [27/46] Kidney glomerular - Podocyte: 3 samples
##   [28/46] Kidney tubular - Endothelium: 3 samples
##   [29/46] Kidney tubular - Epithelium: 3 samples
##   [30/46] Liver - Hepatocyte: 6 samples
##   [31/46] Lung alveolar - Endothelium: 3 samples
##   [32/46] Lung alveolar - Epithelium: 3 samples
##   [33/46] Lung bronchus - Epithelium: 3 samples
##   [34/46] Lung interstitial - Macrophages: 3 samples
##   [35/46] Pancreas - Acinar: 4 samples
##   [36/46] Pancreas - Alpha: 3 samples
##   [37/46] Pancreas - Beta: 3 samples
##   [38/46] Pancreas - Delta: 3 samples
##   [39/46] Pancreas - Duct: 4 samples
##   [40/46] Pancreas - Endothelium: 4 samples
##   [41/46] Prostate - Epithelium: 4 samples
##   [42/46] Small intestine - Epithelium: 3 samples
##   [43/46] Thyroid - Epithelium: 3 samples
##   [44/46] Tongue - Epithelium: 4 samples
##   [45/46] Tonsil palatine - Epithelium: 3 samples
##   [46/46] Vascular saphenous - Endothelium: 3 samples
## Writing /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/pctSD_perCellType_allCpGs.tsv ...
## Done!

