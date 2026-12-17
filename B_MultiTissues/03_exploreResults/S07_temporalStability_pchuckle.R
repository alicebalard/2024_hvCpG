################################################################################
## S07 — Replicate Derakhshan et al. 2022 (NAR) Supplementary Figure S6
##       with OUR top 1% hvCpGs (202,493 CpGs, atlas-wide score) instead of
##       Maria's 4,143 hvCpGs.
##
## What Maria did (copied from the paper; used as the spec for this script):
##
##  Distribution-matched controls (Methods): for each hvCpG, a two-sided
##     Kolmogorov-Smirnov test (ks.test) compares its methylation Beta values
##     with those of EVERY background CpG; the background
##     CpG with the GREATEST p-value is chosen, and it must have p > 0.1
##     (otherwise that hvCpG has no control and is dropped).
##     - Fig S6A ('t0 distribution-matched controls'): matching done in the
##       Flanagan et al. data at the FIRST time point (GEO GSE61151).
##     - Fig S6B ('distribution-matched controls'): matching done in Maria's
##       'Blood_Cauc' dataset (as Maria; file copied from the LSHTM server,
##       see section 0 (g)). These controls are also used in S08 (EWAS traits).
##
##  Fig S6A: violins of the per-probe temporal ICC (Flanagan et al. 2015; WBC
##     samples ~6 years apart, 92 women) for hvCpGs, t0 distribution-matched
##     controls and array background. Dashed line at ICC = 0.5 (Flanagan's
##     "temporally stable" threshold). *** = Wilcoxon PAIRED signed-rank test
##     (hvCpG vs its own control) p < 0.001. Text reports % with ICC > 0.5
##     (Flanagan's definition of stable-VMPs: ICC > 0.50).
##
##  Fig S6B: proportion of hvCpGs, distribution-matched controls and array
##     background overlapping probes with increasing variability with age in
##     whole blood (age-variably methylated probes, Slieker et al. 2016, 18-88
##     yrs). Error bars = bootstrapped 95% CI ("All bootstrapped 95% confidence
##     intervals were calculated over 1000 bootstrap samples").
##
##  Probe reliability (Methods), applied here as Maria did (switch
##     `remove_unreliable` below): a 450K probe is technically UNRELIABLE if
##     ICC <= 0.4  in Sugden et al. 2020 (450K vs EPIC, 365 blood samples), OR
##     ICC <= 0.37 in Bose et al. 2014 (technical replicates, 265 ARIC samples).
##     Unreliable probes are removed from the hvCpGs and from the candidate
##     controls, NOT from the array background shown in the plots (with these
##     thresholds ~75% of 450K probes are "unreliable", mostly invariant
##     probes; Maria's plotted background, median ICC ~0.1, is unfiltered).
##
## Differences with Maria:
##  - hvCpGs = our top 1% WGBS atlas CpGs that are on the 450K array.
##  - hvCpGs are never candidate controls (see ASSUMPTION 2).
##
## Points where the paper is not explicit, and what this script does
## (marked "## ASSUMPTION" in the code):
##  (1) Controls are picked independently for each hvCpG, so one background
##      CpG can be the control of several hvCpGs (the paper describes a
##      per-hvCpG choice with no mention of removing used controls).
##  (2) Candidate controls = array-background CpGs that are NOT hvCpGs.
##      (Keeping hvCpGs among the candidates matches each hvCpG to itself:
##      KS p = 1, so every control would be its own hvCpG.)
##  (3) Our "array background" = 450K probes whose hg38 position is among the
##      CpGs scored in our atlas analysis (her definition: CpGs covered in >= 15
##      of her 30 datasets; this is the analogue for our data).
##
## Run on the server: the KS matching compares every hvCpG with every
## candidate probe (C++ via Rcpp, ~1 min on one core).
################################################################################

## Ran with:
## qsub -V -cwd -j y -N S07 -l tmem=24G,h_vmem=24G,h_rt=03:59:59 -b y Rscript S07_temporalStability_pchuckle.R
## (Blood_Cauc has many more samples than GSE61151: more memory and time for its matching)

#####################################################################
## Prepare: packages, settings, output folder, probe <-> hg38 dictionary
library(here)
source(here("B_MultiTissues", "quiet_library.R"))
library(data.table)
library(ggplot2)
library(Rcpp)
library(parallel)

if (!exists("functionsLoaded")) {
  source(here("B_MultiTissues/03_exploreResults", "functions.R"))}

variant <- "SNP_SDASMrm"
set.seed(1234)
ncores  <- 1           # cores for the KS matching. 1 is enough (~1 min for ~1,200 hvCpGs
                       # x ~320,000 candidates) and avoids forked workers: on SGE, h_vmem
                       # counts each fork's full virtual memory, which can kill the job
K_cand  <- 50          # see section 3: number of smallest-D candidates re-tested with ks.test
remove_unreliable <- TRUE   # TRUE = remove technically unreliable 450K probes, as Maria
                            # (needs the Sugden and Bose tables, section 0 (e) and (f))

outdir <- here("B_MultiTissues/dataOut/figures/script07")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## x-axis labels of all plots: one word per line, and "hvCpGs" shown as "top 1% hvCpGs"
set_labels <- function(x) sub("^hvCpGs$", "top 1%\nhvCpGs", gsub(" ", "\n", x))

## Probe <-> hg38 dictionary: dico$CpG (cg probe ID), dico$chrpos_hg38
source(here("B_MultiTissues/03_exploreResults/makeProbes2GenDictionary.R"))
#####################################################################

################################################################################
## 0. INPUT FILES 
################################################################################
## (a) Our hvCpGs: the exact top 1% (202,493 hg38 positions, written in S05)
top1pc_file <- here("B_MultiTissues/dataOut/CpG2extractS05_top1pc.txt")

## (b) All CpGs scored in our atlas analysis (20,249,285 hg38 positions, column
##     chr_pos, same format as dico$chrpos_hg38) -> defines our "array background".
##     Same table S05 uses to write the top 1% file.
allCpGs_file <- here("gitignore/table3layers_coveredIn3dt.RDS")

## (c) Flanagan et al. 2015 (Cancer Epidemiol Biomarkers Prev 24:221), GEO GSE61151
##     (92 women, white blood cells at baseline T0 and ~6 years later T1)

flanagan_dir <- here("gitignore/Flanagan2015")
##  - per-probe temporal ICC (computed by the authors on M values after
##    peak-based correction + ComBat); columns ID_REF, ICC, lbound, ubound, p.value

flanagan_icc_file <- file.path(flanagan_dir, "GSE61151_Summary_icc_M.txt")
##  - GenomeStudio matrix (485,577 probes x 192 arrays; per array: AVG_Beta,
##    Signal_A, Signal_B, Detection Pval), used for the KS matching at T0

flanagan_mat_file <- file.path(flanagan_dir, "GSE61151_Matrix_raw_signal.txt")
##  - GEO sample annotation (series matrix): links each array ('label: p1A1')
##    to its woman ('subjectid for matching') and time point ('round: 1' = T0,
##    'round: 2' = T1). Downloaded from GEO if absent.

flanagan_series_file <- file.path(flanagan_dir, "GSE61151_series_matrix.txt.gz")

## (d) Slieker et al. 2016 (Genome Biol 17:191), Additional file 2: validated
##     age-variably methylated probes (aVMPs); columns Chromosome, Start, End, CpG
slieker_file <- here("gitignore/Slieker2016/13059_2016_1053_MOESM2_ESM.xlsx")

## (e) Sugden et al. 2020 (Patterns 1:100014), Data S1 (mmc2.xlsx): per-probe
##     reliability (ICC) between 450K and EPIC measurements of the same 365 blood
##     samples; 438,593 probes. Sheet "Data Table 1", header on row 3 (skip 2
##     title lines); columns 'Illumina Probe ID' and 'Reliability'.
sugden <- list(file = here("gitignore/Sugden2020/mmc2.xlsx"), sheet = "Data Table 1", skip = 2,
               probe_col = "Illumina Probe ID", icc_col = "Reliability")

## (f) Bose et al. 2014 (BMC Bioinformatics 15:312), ICC_values.csv: per-probe ICC
##     between technical replicates (450K, 265 ARIC blood samples); 485,577
##     probes. Columns 'ilmnid(CpG site)' and 'ICC value' (its 'QC_drop' column
##     is not used: Maria's rule is the ICC threshold only).
bose   <- list(file = here("gitignore/Bose2014/ICC_values.csv"), sheet = NULL, skip = 0,
               probe_col = "ilmnid(CpG site)", icc_col = "ICC value")

## (g) Maria's 'Blood_Cauc' dataset (Caucasian whole blood, 450K; her Supp Table
##     S1), as she processed it: BMIQ-normalised, adjusted for 10 PCs, age and
##     sex, outliers removed. One RDS file: probes (rownames) x samples.
##     Only this file is needed. It is on the LSHTM server, in
##     "/mnt/sod/old_user_accounts/p3/maria/PhD/Data/datasets/GEO/BMIQ + 10 PCs + age + sex OUTLIERS REMOVED/Blood_Cauc.RDS"
##     (the folder read by 01_dataPrep/prepDatasetsMaria_LSHTMserver/S01): copy it to:
bloodcauc_file <- here("gitignore/Derakhshan2022_BloodCauc/Blood_Cauc.RDS")

################################################################################
## 1. hvCpG set and array background
##    What this step does:
##    - reads the two published per-probe tables used in the figure;
##    - turns our top 1% CpGs (hg38 positions) into 450K probe IDs = hvCpGs;
##    - defines the array background (450K probes among the CpGs we scored);
##    - removes technically unreliable probes (if remove_unreliable);
##    - defines the candidate controls (background minus hvCpGs).
################################################################################
## Flanagan temporal ICC: one row per probe (probe, value)
flanagan <- unique(fread(flanagan_icc_file)[!is.na(ICC), .(probe = ID_REF, value = ICC)], by = "probe")
## Slieker age-variably methylated probes: one row per probe (probe)
slieker  <- unique(as.data.table(readxl::read_excel(slieker_file))[, .(probe = CpG)])
message(sprintf("Flanagan ICC: %s probes; Slieker aVMPs: %s probes",
                format(nrow(flanagan), big.mark = ","), format(nrow(slieker), big.mark = ",")))

# Flanagan ICC: 484,949 probes; Slieker aVMPs: 6,366 probes

## Our top 1% (hg38 positions) -> 450K probe IDs: these are our hvCpGs
top1pc <- fread(top1pc_file, header = FALSE)[[1]]
stopifnot(length(unique(top1pc)) == 202493)

## dico also holds EPIC-only probes: keep 450K probes only (all reference data are 450K)

dico450 <- dico[dico$array %in% c("450k", "450k and EPIC"), ]
to_probe <- function(chrpos) unique(na.omit(dico450$CpG[match(chrpos, dico450$chrpos_hg38)]))
hv_probes <- to_probe(top1pc)

## Array background (ASSUMPTION 3): 450K probes scored in our atlas
allCpGs    <- readRDS(allCpGs_file)$chr_pos
background <- to_probe(allCpGs); rm(allCpGs); invisible(gc())   # free the 20M-row table
stopifnot(all(hv_probes %in% background))
## Check of the probe -> hg38 mapping: if only ~half of the 450K probes are found
## among our scored CpGs, suspect a strand offset (probe C on - strand = pos + 1)
message(sprintf("%.1f%% of 450K probes are among our scored CpGs",
                100 * length(background) / length(unique(dico450$CpG))))
# 66.0% of 450K probes are among our scored CpGs

cat(sprintf("Top 1%% hvCpGs: %s; on the 450K array: %s. Array background: %s probes.\n",
            format(length(top1pc), big.mark = ","), format(length(hv_probes), big.mark = ","),
            format(length(background), big.mark = ",")))
# Top 1% hvCpGs: 202,493; on the 450K array: 1,244. Array background: 320,396 probes.

## Technical reliability, as Maria: a probe is unreliable if its ICC is <= 0.4
## in Sugden et al. (450K vs EPIC) OR <= 0.37 in Bose et al. (technical
## replicates). Probes absent from a table are not called unreliable by it.
## Unreliable probes are removed from the hvCpGs and from the candidate
## controls (as in the paper). The array background used in the plots keeps
## all probes, as in Maria's figure.
## Read one published ICC table and keep two columns: probe, icc
## (always read: also used by the technical-replicate figure, section 7)
read_icc <- function(r) {
  x <- if (grepl("\\.xlsx?$", r$file)) as.data.table(readxl::read_excel(r$file, sheet = r$sheet, skip = r$skip)) else
    fread(r$file, skip = r$skip)
  if (!all(c(r$probe_col, r$icc_col) %in% names(x)))
    stop(r$file, ": columns '", r$probe_col, "' and '", r$icc_col, "' not found. ",
         "Columns are: ", paste(names(x), collapse = ", "), ". Edit section 0.")
  unique(data.table(probe = x[[r$probe_col]], icc = as.numeric(x[[r$icc_col]]))[!is.na(icc)], by = "probe")
}
sugden_icc <- read_icc(sugden)
bose_icc   <- read_icc(bose)
hv_all_probes <- hv_probes       # top 1% on the 450K BEFORE the reliability filter (section 7)

if (remove_unreliable) {
  unreliable <- union(sugden_icc[icc <= 0.4,  probe],     # Sugden threshold
                      bose_icc  [icc <= 0.37, probe])     # Bose threshold
  message(sprintf(paste0("Unreliable 450K probes: %s (Sugden: %s of %s; Bose: %s of %s). ",
                         "Removed: %s of %s hvCpGs; %s of %s background probes are not candidate controls."),
                  format(length(unreliable), big.mark = ","),
                  format(sum(sugden_icc$icc <= 0.4), big.mark = ","), format(nrow(sugden_icc), big.mark = ","),
                  format(sum(bose_icc$icc <= 0.37), big.mark = ","), format(nrow(bose_icc), big.mark = ","),
                  format(sum(hv_probes %in% unreliable), big.mark = ","), format(length(hv_probes), big.mark = ","),
                  format(sum(background %in% unreliable), big.mark = ","), format(length(background), big.mark = ",")))
  hv_probes <- setdiff(hv_probes, unreliable)
} else unreliable <- character(0)

## Candidate controls for the KS matching: reliable background probes that are
## not hvCpGs (ASSUMPTION 2)
candidates <- setdiff(setdiff(background, unreliable), hv_probes)

################################################################################
## 2. Methylation matrix for the matching
##    What this step does: builds the Beta matrix of the Flanagan samples at the
##    first time point (T0): rows = probes, columns = one array per woman.
##    Built once from the GenomeStudio file, saved, and re-read on later runs.
##    (i) read Betas + detection p-values; (ii) find the T0 arrays in the GEO
##    annotation; (iii) apply Flanagan's quality control.
################################################################################
f_t0 <- here("gitignore/Flanagan2015/GSE61151_t0_betas.RDS")

if (!file.exists(f_t0)) {
  ## (i) Read the Beta and detection p-value columns of the 192 arrays only
  ##     (skip the Signal_A/B columns)
  ##     The file starts with a few description lines before the header:
  ##     start reading at the header line (the first line containing "TargetID")
  hdr  <- names(suppressWarnings(fread(flanagan_mat_file, skip = "TargetID", nrows = 0)))
  bcol <- grep("AVG_Beta$",       hdr, value = TRUE)
  pcol <- grep("Detection.?Pval$", hdr, value = TRUE)
  arrays <- sub("[. ]AVG_Beta$", "", bcol)
  stopifnot(length(bcol) > 0, length(bcol) == length(pcol),
            identical(arrays, sub("[. ]Detection.?Pval$", "", pcol)))
  ##     Data rows start with an unnamed row number (773 fields vs 772 names):
  ##     fread warns and names it itself; the check below confirms the alignment
  mat <- suppressWarnings(fread(flanagan_mat_file, skip = "TargetID", select = c("TargetID", bcol, pcol)))
  stopifnot(nrow(mat) > 480000,                  # 485,577 probes
            mean(grepl("^c[gh]", mat$TargetID)) > 0.99)
  betas <- as.matrix(mat[, ..bcol]); detp <- as.matrix(mat[, ..pcol])
  dimnames(betas) <- dimnames(detp) <- list(mat$TargetID, arrays); rm(mat)

  ## (ii) Which arrays are T0? From the GEO sample annotation, which gives for
  ##      each array its name (label), woman (subject), round (1 = T0) and age
  library(GEOquery)
  ##     Downloaded once into gitignore/Flanagan2015/ (R's default 60 s download
  ##     timeout is often too short for GEO, hence timeout = 600)
  series_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61151/matrix/GSE61151_series_matrix.txt.gz"
  if (!file.exists(flanagan_series_file)) {
    old <- options(timeout = max(600, getOption("timeout")))
    ok <- tryCatch(download.file(series_url, flanagan_series_file, mode = "wb") == 0,
                   error = function(e) FALSE, warning = function(w) FALSE)
    options(old)
    if (!ok) {
      unlink(flanagan_series_file)               # no partial file left behind
      stop("Could not download the GEO sample annotation. Download it by hand from\n  ",
           series_url, "\nand save it as\n  ", flanagan_series_file)
    }
  }
  gse <- getGEO(filename = flanagan_series_file, getGPL = FALSE)
  pd <- as.data.table(pData(gse), keep.rownames = "GSM")
  ## The 'characteristics' fields are not in fixed columns (technical duplicates
  ## carry an extra 'dup_label' field, which shifts the others): parse every
  ## "key: value" field, whatever its column
  chr_cols <- grep("^characteristics_ch1", names(pd), value = TRUE)
  kv <- melt(pd[, lapply(.SD, as.character), by = GSM, .SDcols = chr_cols],
             id.vars = "GSM", value.name = "kv")[!is.na(kv) & grepl(":", kv)]
  kv[, `:=`(key = trimws(sub(":.*", "", kv)), value = trimws(sub("^[^:]*:", "", kv)))]
  ann <- dcast(kv[key %in% c("label", "round", "duplicate", "subjectid for matching", "agebloodtaken")],
               GSM ~ key, value.var = "value", fun.aggregate = function(x) x[1], fill = NA)
  setnames(ann, c("subjectid for matching", "agebloodtaken"), c("subject", "age"))
  ann[, age := suppressWarnings(as.numeric(age))]
  stopifnot(all(ann$label %in% arrays))
  print(ann[, .N, by = .(round, duplicate)][order(round, duplicate)])
  ## round 1 = T0: check that every woman is older at round 2
  ages <- dcast(ann[duplicate == "0" & round %in% c("1", "2")], subject ~ round, value.var = "age",
                fun.aggregate = function(x) x[1])
  message(sprintf("Age at round 2 minus round 1: median %.1f years (range %s)",
                  median(ages[["2"]] - ages[["1"]], na.rm = TRUE),
                  paste(range(ages[["2"]] - ages[["1"]], na.rm = TRUE), collapse = " to ")))
  stopifnot(all(ages[["2"]] > ages[["1"]], na.rm = TRUE))
  ## T0 arrays: round 1, one array per woman (the original rather than its
  ## technical duplicate)
  t0 <- ann[round == "1" & !is.na(subject)][order(duplicate)][!duplicated(subject)]
  t0_arrays <- t0$label
  message(sprintf("GEO samples: %d; arrays in matrix: %d; T0 arrays (one per woman): %d (paper: 92 women)",
                  nrow(ann), length(arrays), length(t0_arrays)))
  stopifnot(length(t0_arrays) >= 85)
  ## (iii) Flanagan QC: Beta = NA where detection p > 0.05; drop probes not
  ##       detected in > 20% of the T0 samples
  betas <- betas[, t0_arrays]; detp <- detp[, t0_arrays]
  betas[detp > 0.05] <- NA
  betas <- betas[rowMeans(is.na(betas)) <= 0.2, ]
  message(sprintf("T0 Beta matrix: %s probes x %d samples",
                  format(nrow(betas), big.mark = ","), ncol(betas)))
  saveRDS(betas, f_t0); rm(betas, detp)
}

#     round duplicate     N
# 1:      1         0    90
# 2:      1         1     2
# 3:      2         0    90
# 4:      2         1     2
# 5:     NA         1     4
# Age at round 2 minus round 1: median 6.0 years (range 5 to 7)
# GEO samples: 188; arrays in matrix: 192; T0 arrays (one per woman): 92 (paper: 92 women)
# T0 Beta matrix: 484,960 probes x 92 samples

betas_t0 <- readRDS(f_t0)

################################################################################
## 3. Distribution-matched controls
##    What this step does: gives each hvCpG one control CpG whose T0 Beta
##    values have the same distribution, so that a difference in ICC between
##    hvCpGs and controls cannot come from their level or spread of methylation.
##
##    Rule, exactly as in the paper:
##    for each hvCpG, ks.test against every background CpG, keep the one with the greatest p-value, require p > 0.1.
##
##  Implementation (same result, feasible run time):
##  - The KS p-value is a decreasing function of the KS statistic D for a
##    given pair of sample sizes. So the background CpG with the greatest
##    p-value is among those with the smallest D.
##  - Step 1 (C++): D for every hvCpG x background pair; keep the K_cand
##    smallest D per hvCpG.
##  - Step 2 (R): run the real ks.test (default settings, as Maria) on these
##    K_cand candidates and take the one with the greatest p-value (on ties in
##    p, the one with the smallest D, then the first in background order).
##    Checked against brute-force ks.test on every candidate (simulated Betas,
##    n = 92, with/without NAs and ties): same maximal p-value in every case. With no missing values (same n everywhere)
##    this is identical to testing all background CpGs; with a few NAs (n
##    differs slightly between probes) K_cand = 50 makes a miss very unlikely.
################################################################################
cppFunction('
IntegerMatrix topK_minD(NumericVector qv, IntegerVector qs, IntegerVector ql,
                        NumericVector cv, IntegerVector cs, IntegerVector cl, int K) {
  int nq = ql.size(), nc = cl.size();
  IntegerMatrix out(nq, K);
  std::fill(out.begin(), out.end(), NA_INTEGER);
  for (int q = 0; q < nq; q++) {
    const double* x = &qv[qs[q]]; int n1 = ql[q];
    std::vector<double> bestD(K, 2.0); std::vector<int> bestI(K, -1);
    for (int c = 0; c < nc; c++) {
      const double* y = &cv[cs[c]]; int n2 = cl[c];
      if (n2 == 0) continue;
      // two-sample KS statistic on sorted vectors (ties handled by advancing both)
      int i = 0, j = 0; double d = 0.0; bool stop = false;
      while (i < n1 && j < n2) {
        double v = std::min(x[i], y[j]);
        while (i < n1 && x[i] <= v) i++;
        while (j < n2 && y[j] <= v) j++;
        // exact integer numerator: identical D values compare equal (no float noise)
        double diff = (double)std::llabs((long long)i * n2 - (long long)j * n1) / ((double)n1 * n2);
        if (diff > d) { d = diff; if (d >= bestD[K-1]) { stop = true; break; } }
      }
      if (stop || d >= bestD[K-1]) continue;          // strict: keeps the first on ties
      int pos = K - 1;
      while (pos > 0 && bestD[pos-1] > d) { bestD[pos] = bestD[pos-1]; bestI[pos] = bestI[pos-1]; pos--; }
      bestD[pos] = d; bestI[pos] = c;
    }
    for (int k = 0; k < K; k++) if (bestI[k] >= 0) out(q, k) = bestI[k] + 1;
  }
  return out;
}', plugins = "cpp11")   # C++11 is enough: compiles with old system g++ (pchuckle has no -std=gnu++14)

## Helper: turn a Beta matrix into sorted vectors without NAs, one per probe,
## stored end to end (the format the C++ function reads)
flatten <- function(M) {
  l   <- lapply(seq_len(nrow(M)), function(i) sort(M[i, ]))   # sort() drops NAs
  len <- lengths(l)
  list(v = unlist(l, use.names = FALSE), len = len,
       start = c(0L, cumsum(len)[-length(len)]), raw = l)
}

## Match every hvCpG: C++ shortlist of the 50 closest candidates, then the real
## ks.test on that shortlist; keep the best, if p > 0.1. Saved to a file named
## after `tag`, and re-read on later runs.
ks_match <- function(betas, hv, cand, tag) {
  f_out <- file.path(here("gitignore"), paste0("S07_KSmatched_", tag, "_", variant, ".tsv"))
  if (file.exists(f_out)) {
    res <- fread(f_out)
    ## A cache from the earlier version (hvCpGs among the candidates) holds
    ## self-matches: ignore it and match again
    if (!any(res$ctrl_probe %in% hv)) return(res)
    message("[", tag, "] cached matches use hvCpGs as controls: matching again")
  }
  
  hv   <- intersect(hv,   rownames(betas))       # hvCpGs covered in this dataset
  cand <- intersect(cand, rownames(betas))
  Q <- flatten(betas[hv,   , drop = FALSE])
  C <- flatten(betas[cand, , drop = FALSE])
  keepQ <- Q$len > 0
  message(sprintf("[%s] matching %d hvCpGs against %d candidate controls (%d cores)",
                  tag, sum(keepQ), length(cand), ncores))
  
  idx    <- which(keepQ)
  chunks <- split(idx, cut(seq_along(idx), ncores * 4, labels = FALSE))
  res <- rbindlist(mclapply(chunks, function(ii) {
    top <- topK_minD(Q$v, Q$start[ii], Q$len[ii], C$v, C$start, C$len, K_cand)
    rbindlist(lapply(seq_along(ii), function(r) {
      cc <- na.omit(top[r, ])
      p  <- vapply(cc, function(ci) suppressWarnings(ks.test(Q$raw[[ii[r]]], C$raw[[ci]])$p.value), 0)
      b  <- which.max(p)
      data.table(hv_probe = hv[ii[r]], ctrl_probe = cand[cc[b]], ks_p = p[b])
    }))
  }, mc.cores = ncores))
  
  res <- res[ks_p > 0.1]                         # paper: require P > 0.1
  stopifnot(!any(res$ctrl_probe %in% hv))        # controls are never hvCpGs
  message(sprintf("[%s] %d of %d hvCpGs matched (KS p > 0.1)", tag, nrow(res), sum(keepQ)))
  fwrite(res, f_out, sep = "\t")
  res
}

## First matching, at T0 in GSE61151: controls for Fig S6A (as Maria). The file name records whether
## unreliable probes were removed, so the two versions are saved separately.
matched_t0 <- ks_match(betas_t0, hv_probes, candidates,
                       paste0("GSE61151t0", if (remove_unreliable) "_reliable"))

## Check plot (as Maria's Fig S3): the Beta distributions of hvCpGs and of
## their controls should look alike
pS3 <- rbind(
  data.table(set = "top 1% hvCpGs",          beta = as.vector(betas_t0[matched_t0$hv_probe, ])),
  data.table(set = "t0 distribution-matched controls", beta = as.vector(betas_t0[matched_t0$ctrl_probe, ]))) |>
  ggplot(aes(beta, colour = set)) + geom_density() +
  scale_colour_manual(values = c("top 1% hvCpGs" = "orange", "t0 distribution-matched controls" = "grey50")) +
  labs(x = "Methylation Beta (GSE61151, t0)", y = "Density", colour = NULL) +
  theme_minimal() + theme(legend.position = "top")
ggsave(file.path(outdir, "check_KSmatching_GSE61151t0.pdf"), pS3, width = 5, height = 4)

## Second matching, in Maria's Blood_Cauc dataset (as Maria, for Fig S6B and
## for the EWAS analysis in S08). Same hvCpGs, same reliable candidates, same
## KS method; only the Beta values used for matching change.
if (!file.exists(bloodcauc_file))
  stop("Missing ", bloodcauc_file, ": copy Blood_Cauc.RDS from the LSHTM server (section 0 (g))")
betas_bc <- readRDS(bloodcauc_file)
bc_background <- intersect(background, rownames(betas_bc))   # array background covered in Blood_Cauc (Fig S6B)
betas_bc <- as.matrix(betas_bc[rownames(betas_bc) %in% c(hv_probes, candidates), ])  # keep needed rows only
message(sprintf("Blood_Cauc: %s samples; %s of %s hvCpGs and %s of %s candidate controls covered",
                ncol(betas_bc), format(sum(hv_probes %in% rownames(betas_bc)), big.mark = ","),
                format(length(hv_probes), big.mark = ","),
                format(sum(candidates %in% rownames(betas_bc)), big.mark = ","),
                format(length(candidates), big.mark = ",")))
matched_bc <- ks_match(betas_bc, hv_probes, candidates,
                       paste0("BloodCauc", if (remove_unreliable) "_reliable"))

pS3bc <- rbind(
  data.table(set = "top 1% hvCpGs",                 beta = as.vector(betas_bc[matched_bc$hv_probe, ])),
  data.table(set = "distribution-matched controls", beta = as.vector(betas_bc[matched_bc$ctrl_probe, ]))) |>
  ggplot(aes(beta, colour = set)) + geom_density() +
  scale_colour_manual(values = c("top 1% hvCpGs" = "orange", "distribution-matched controls" = "grey50")) +
  labs(x = "Methylation Beta (Blood_Cauc, Maria's processing)", y = "Density", colour = NULL) +
  theme_minimal() + theme(legend.position = "top")
ggsave(file.path(outdir, "check_KSmatching_BloodCauc.pdf"), pS3bc, width = 5, height = 4)
rm(betas_bc); invisible(gc())

################################################################################
## 4. Figure S6A — temporal ICC (Flanagan et al.)
##    What this step does: compares the temporal ICC of hvCpGs, of their own
##    controls and of the array background (violins), tests hvCpG vs control
##    with a paired Wilcoxon test, and counts % temporally stable (ICC > 0.5).
################################################################################
set_cols <- c("hvCpGs" = "orange",
              "t0_distribution-matched controls" = "grey75",
              "distribution-matched controls" = "grey75",
              "array background" = "grey35")

## Pairs (hvCpG, its control) where both have a Flanagan ICC (paired design)
pairsA <- merge(matched_t0, flanagan[, .(hv_probe = probe, icc_hv = value)], by = "hv_probe")
pairsA <- merge(pairsA,     flanagan[, .(ctrl_probe = probe, icc_ctrl = value)], by = "ctrl_probe")

dA <- rbind(data.table(set = "hvCpGs", icc = pairsA$icc_hv),
            data.table(set = "t0_distribution-matched controls", icc = pairsA$icc_ctrl),
            data.table(set = "array background",
                       icc = flanagan[probe %in% background, value]))
dA[, set := factor(set, levels = c("hvCpGs", "t0_distribution-matched controls", "array background"))]

## Paired test: each hvCpG against its own control; stars for the bracket
wA <- wilcox.test(pairsA$icc_hv, pairsA$icc_ctrl, paired = TRUE)
starsA <- if (wA$p.value < 0.001) "***" else if (wA$p.value < 0.01) "**" else if (wA$p.value < 0.05) "*" else "n.s."
summA  <- dA[, .(n = .N, median_ICC = median(icc), pct_stable = 100 * mean(icc > 0.5)), by = set]
print(summA); print(wA)

pS6A <- ggplot(dA, aes(set, icc, fill = set)) +
  geom_violin(colour = NA, scale = "width") +
  geom_hline(yintercept = 0.5, linetype = 2) +
  annotate("segment", x = 1, xend = 2, y = 1.08, yend = 1.08) +
  annotate("segment", x = c(1, 2), xend = c(1, 2), y = 1.08, yend = 1.05) +
  annotate("text", x = 1.5, y = 1.12, label = starsA) +
  scale_fill_manual(values = set_cols) +
  scale_x_discrete(labels = set_labels) +
  scale_y_continuous(limits = c(-0.5, 1.15), breaks = seq(-0.5, 1, 0.5)) +
  labs(x = NULL, y = "Intra-class correlation coefficient\nin WBCs (Flanagan et al.)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

################################################################################
## 5. Figure S6B — overlap with age-variably methylated probes (Slieker et al.)
##    What this step does: for hvCpGs, their controls and the array background,
##    the proportion that are age-variably methylated probes, with a 95% CI
##    from 1,000 bootstrap samples (resampling CpGs with replacement).
################################################################################
## hvCpG-control pairs matched in Blood_Cauc (as Maria); background = array
## background covered in Blood_Cauc
setsB <- list("hvCpGs"                        = matched_bc$hv_probe,
              "distribution-matched controls" = matched_bc$ctrl_probe,   # kept as pairs (may repeat, ASSUMPTION 1)
              "array background"              = bc_background)

dB <- rbindlist(lapply(names(setsB), function(s) {
  hit <- setsB[[s]] %in% slieker$probe
  bt  <- replicate(1000, mean(sample(hit, replace = TRUE)))    # 1000 bootstrap samples
  data.table(set = s, n = length(hit), prop = mean(hit),
             lo = quantile(bt, 0.025), hi = quantile(bt, 0.975))
}))
dB[, set := factor(set, levels = names(setsB))]
print(dB)

pS6B <- ggplot(dB, aes(set, prop, fill = set)) +
  geom_col() +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  scale_fill_manual(values = set_cols) +
  scale_x_discrete(labels = set_labels) +
  labs(x = NULL, y = "Proportion of CpGs overlapping\nage variably methylated probes\n(Slieker et al.)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

figS6 <- cowplot::plot_grid(pS6A, pS6B, nrow = 1, labels = c("A", "B"), align = "h", axis = "b")
ggsave(file.path(outdir, "FigS6_temporalStability_top1pc.pdf"), figS6, width = 9, height = 5.5, bg = "white")

################################################################################
## 6. Numbers for the text
##    What this step does: prints the two Results sentences (same wording as
##    Maria's) with the numbers of this run, plus a draft figure legend.
################################################################################
cat(sprintf(paste0(
  "\nThe temporal stability of hvCpGs was %s than that of controls (Wilcoxon paired ",
  "signed-rank test P = %.1e), with %.0f%% of hvCpGs considered temporally stable versus ",
  "%.0f%% of controls (n = %d pairs; array background: %.0f%%).\n",
  "%.1f%% of hvCpGs overlapped CpGs that show increased methylation variability with age, ",
  "compared to %.1f%% of distribution-matched controls (Blood_Cauc; n = %d pairs) and %.1f%% of the array background.\n"),
  ifelse(median(pairsA$icc_hv) > median(pairsA$icc_ctrl), "significantly greater", "lower"),
  wA$p.value, summA[set == "hvCpGs", pct_stable],
  summA[set == "t0_distribution-matched controls", pct_stable], nrow(pairsA),
  summA[set == "array background", pct_stable],
  100 * dB[set == "hvCpGs", prop], 100 * dB[set == "distribution-matched controls", prop],
  nrow(matched_bc), 100 * dB[set == "array background", prop]))

## Legend (fill in n from the console):
# Figure SX. Methylation at hvCpGs is stable with age. A) The distribution of temporal
# ICC scores at N top 1% hvCpGs and CpGs with similar distribution of methylation Beta
# values at the first time-point (t0) covered in the Flanagan et al. (2015) dataset (see
# Methods). The horizontal line at ICC = 0.5 indicates the threshold specified by Flanagan
# et al. (2015) above which probes are considered to be temporally stable. *** indicates
# Wilcoxon paired signed-rank test p-value < 0.001. B) The proportion of the N top 1% hvCpGs and
# their distribution-matched controls (matched in the 'Blood_Cauc' dataset of Derakhshan
# et al. 2022) that overlap probes showing increased variability with age in whole blood in a study of
# 18-to-88-year olds by Slieker et al. (2016). Error bars: bootstrapped 95% CI (1000 samples).


################################################################################
## 7. Technical reliability of hvCpGs (technical replicates; not in Maria's Fig S6)
##    What this step does: shows that top 1% hvCpGs are measured reliably, using
##    the published per-probe ICCs between technical replicates (Bose et al.
##    2014) and between 450K and EPIC (Sugden et al. 2020).
##    - hvCpGs are taken BEFORE the reliability filter (all 1,244 on the 450K),
##      otherwise the comparison is circular (the filter uses these ICCs).
##    - ICC is high whenever between-person variance is high, so hvCpGs are
##      compared with their own distribution-matched controls (same KS matching
##      as section 3, at T0 in the Flanagan data), chosen among ALL background
##      probes (reliable or not) that are not hvCpGs; plus the array background.
##    - Paired Wilcoxon test hvCpG vs its control; % below Maria's thresholds
##      (Bose ICC <= 0.37, Sugden ICC <= 0.4) = % "technically unreliable".
################################################################################
cand_all   <- setdiff(background, hv_all_probes)            # all background, no filter
matched_all <- ks_match(betas_t0, hv_all_probes, cand_all, "GSE61151t0_allProbes")

tech_cols <- c("hvCpGs" = "orange", "distribution-matched controls" = "grey75",
               "array background" = "grey35")

## One panel: ICC of hvCpGs, their controls and the background for one table
tech_panel <- function(tab, thr, ylab) {
  ## Pairs where both the hvCpG and its control have an ICC in this table
  pr <- merge(matched_all, tab[, .(hv_probe = probe, icc_hv = icc)], by = "hv_probe")
  pr <- merge(pr,          tab[, .(ctrl_probe = probe, icc_ctrl = icc)], by = "ctrl_probe")
  d <- rbind(data.table(set = "hvCpGs",                        icc = pr$icc_hv),
             data.table(set = "distribution-matched controls", icc = pr$icc_ctrl),
             data.table(set = "array background",              icc = tab[probe %in% background, icc]))
  d[, set := factor(set, levels = names(tech_cols))]
  w <- wilcox.test(pr$icc_hv, pr$icc_ctrl, paired = TRUE)  # hvCpG vs its own control
  stars <- if (w$p.value < 0.001) "***" else if (w$p.value < 0.01) "**" else if (w$p.value < 0.05) "*" else "n.s."
  summ <- d[, .(n = .N, median_ICC = median(icc), pct_unreliable = 100 * mean(icc <= thr)), by = set]
  top  <- max(d$icc) + 0.08                                   # bracket above the violins
  p <- ggplot(d, aes(set, icc, fill = set)) +
    geom_violin(colour = NA, scale = "width") +
    geom_hline(yintercept = thr, linetype = 2) +              # Maria's unreliability threshold
    annotate("segment", x = 1, xend = 2, y = top, yend = top) +
    annotate("segment", x = c(1, 2), xend = c(1, 2), y = top, yend = top - 0.03) +
    annotate("text", x = 1.5, y = top + 0.04, label = stars) +
    scale_fill_manual(values = tech_cols) +
    scale_x_discrete(labels = set_labels) +
    labs(x = NULL, y = ylab) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  list(plot = p, summ = summ, w = w, n_pairs = nrow(pr))
}
tB <- tech_panel(bose_icc,   0.37, "ICC between technical replicates\n(Bose et al.)")
tS <- tech_panel(sugden_icc, 0.4,  "ICC between 450K and EPIC\n(Sugden et al.)")
print(tB$summ); print(tB$w); print(tS$summ); print(tS$w)

ggsave(file.path(outdir, "FigSX_technicalReliability_top1pc.pdf"),
       cowplot::plot_grid(tB$plot, tS$plot, nrow = 1, labels = c("A", "B"), align = "h", axis = "b"),
       width = 8, height = 5.5, bg = "white")

## Numbers for the text
for (x in list(list(name = "technical replicates (Bose et al.)", r = tB, thr = 0.37),
               list(name = "450K vs EPIC (Sugden et al.)",       r = tS, thr = 0.4))) {
  sm <- x$r$summ
  cat(sprintf(paste0("\n%s: median ICC %.2f at hvCpGs vs %.2f at distribution-matched controls ",
                     "(paired Wilcoxon P = %.1e, n = %d pairs) and %.2f in the array background; ",
                     "%.1f%% of hvCpGs, %.1f%% of controls and %.1f%% of the background have ICC <= %.2f.\n"),
              x$name, sm[set == "hvCpGs", median_ICC], sm[set == "distribution-matched controls", median_ICC],
              x$r$w$p.value, x$r$n_pairs, sm[set == "array background", median_ICC],
              sm[set == "hvCpGs", pct_unreliable], sm[set == "distribution-matched controls", pct_unreliable],
              sm[set == "array background", pct_unreliable], x$thr))
}

## Legend (fill in n from the console):
# Figure SY. Top 1% hvCpGs are measured reliably. A) The distribution of ICCs between
# technical replicates (265 blood samples; Bose et al. 2014) and B) between 450K and EPIC
# measurements of the same 365 blood samples (Sugden et al. 2020), at N top 1% hvCpGs on the
# 450K array (before any reliability filter), at their controls with a similar distribution
# of methylation Beta values at the first time point in the Flanagan et al. data, and at the
# array background. Dashed lines: thresholds below which probes are considered technically
# unreliable (ICC <= 0.37 and <= 0.4). *** indicates paired Wilcoxon signed-rank test
# p-value < 0.001.


## Output of the run WITHOUT the reliability filter (remove_unreliable = FALSE):
## Flanagan ICC: 484,949 probes; Slieker aVMPs: 6,366 probes
## 66.0% of 450K probes are among our scored CpGs
## Top 1% hvCpGs: 202,493; on the 450K array: 1,244. Array background: 320,396 probes.
## [GSE61151t0] cached matches use hvCpGs as controls: matching again
## [GSE61151t0] matching 1224 hvCpGs against 319067 candidate controls (1 cores)
## [GSE61151t0] 1173 of 1224 hvCpGs matched (KS p > 0.1)
## Warning message:
## Removed 1133 rows containing non-finite outside the scale range
## (`stat_density()`). 
##                                 set      n median_ICC pct_stable
##                              <fctr>  <int>      <num>      <num>
## 1:                           hvCpGs   1169  0.8501467   81.18050
## 2: t0_distribution-matched controls   1169  0.7704745   67.06587
## 3:                 array background 320282  0.1171031   13.44909
## 
##         Wilcoxon signed rank test with continuity correction
## 
## data:  pairsA$icc_hv and pairsA$icc_ctrl
## V = 498577, p-value < 2.2e-16
## alternative hypothesis: true location shift is not equal to 0
## 
##                                 set      n       prop          lo         hi
##                              <fctr>  <int>      <num>       <num>      <num>
## 1:                           hvCpGs   1173 0.01193521 0.005967604 0.01875533
## 2: t0_distribution-matched controls   1173 0.02557545 0.017050298 0.03580563
## 3:                 array background 320291 0.01375624 0.013362770 0.01414347
## 
## The temporal stability of hvCpGs was significantly greater than that of controls (Wilcoxon paired signed-rank test P = 6.2e-42), with 81% of hvCpGs considered temporally stable versus 67% of controls (n = 1169 pairs; array background: 13%).
## 1.2% of hvCpGs overlapped CpGs that show increased methylation variability with age, compared to 2.6% of t0 distribution-matched controls (n = 1173 pairs) and 1.4% of the array background.
