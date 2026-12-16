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
##     - Fig S6B ('distribution-matched controls'): Maria matched in her
##       'Blood_Cauc' dataset. HERE WE REUSE THE GSE61151 t0 CONTROLS for
##       Fig S6B (also adult blood, 92 individuals): one matching for both panels.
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
## Difference with Maria: no probe-reliability filter. She removed 450K probes
##  with poor technical ICCs (Sugden et al. 2020; Bose et al. 2014); our hvCpGs
##  come from WGBS with a coverage cutoff, so all top 1% CpGs on the 450K array
##  are kept, and all background probes are candidate controls.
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
## Run on the server: the KS matching is a brute-force search (every hvCpG vs
## every background probe), written in C++ (Rcpp) + parallel over cores.
################################################################################

#####################################################################
## Prepare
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

outdir <- here("B_MultiTissues/dataOut/figures/script07")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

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

################################################################################
## 1. hvCpG set and array background
################################################################################
## Flanagan temporal ICC: probe, value
flanagan <- unique(fread(flanagan_icc_file)[!is.na(ICC), .(probe = ID_REF, value = ICC)], by = "probe")
## Slieker aVMPs: probe
slieker  <- unique(as.data.table(readxl::read_excel(slieker_file))[, .(probe = CpG)])
message(sprintf("Flanagan ICC: %s probes; Slieker aVMPs: %s probes",
                format(nrow(flanagan), big.mark = ","), format(nrow(slieker), big.mark = ",")))

# Flanagan ICC: 484,949 probes; Slieker aVMPs: 6,366 probes

## Our top 1% (hg38) -> 450K probe IDs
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

## Candidate controls for the KS matching: background minus hvCpGs (ASSUMPTION 2)
candidates <- setdiff(background, hv_probes)

################################################################################
## 2. Methylation matrices for the matching
################################################################################
## GSE61151, first time point (T0): Beta matrix (rows = probes, columns = the
## T0 arrays, one per woman). Built once from the GenomeStudio matrix, then cached.
f_t0 <- here("gitignore/Flanagan2015/GSE61151_t0_betas.RDS")
if (!file.exists(f_t0)) {
  ## (i) Betas and detection p-values only (skip the Signal_A/B columns)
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

  ## (ii) Which arrays are T0? From the GEO sample annotation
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
## 3. Distribution matching by Kolmogorov-Smirnov, exactly as in the paper:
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

## Flatten a Beta matrix into sorted, NA-free vectors (one per probe)
flatten <- function(M) {
  l   <- lapply(seq_len(nrow(M)), function(i) sort(M[i, ]))   # sort() drops NAs
  len <- lengths(l)
  list(v = unlist(l, use.names = FALSE), len = len,
       start = c(0L, cumsum(len)[-length(len)]), raw = l)
}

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

matched_t0 <- ks_match(betas_t0, hv_probes, candidates, "GSE61151t0")   # for Fig S6A and S6B

## Sanity plot (as Maria's Fig S3): Beta distributions of hvCpGs vs their controls
pS3 <- rbind(
  data.table(set = "hvCpGs",                 beta = as.vector(betas_t0[matched_t0$hv_probe, ])),
  data.table(set = "t0 distribution-matched controls", beta = as.vector(betas_t0[matched_t0$ctrl_probe, ]))) |>
  ggplot(aes(beta, colour = set)) + geom_density() +
  scale_colour_manual(values = c("orange", "grey50")) +
  labs(x = "Methylation Beta (GSE61151, t0)", y = "Density", colour = NULL) +
  theme_minimal() + theme(legend.position = "top")
ggsave(file.path(outdir, "check_KSmatching_GSE61151t0.pdf"), pS3, width = 5, height = 4)

################################################################################
## 4. Figure S6A — temporal ICC (Flanagan et al.)
################################################################################
set_cols <- c("hvCpGs" = "orange",
              "t0_distribution-matched controls" = "grey75",
              "array background" = "grey35")

## hvCpGs with a t0 control and an ICC for both (paired design)
pairsA <- merge(matched_t0, flanagan[, .(hv_probe = probe, icc_hv = value)], by = "hv_probe")
pairsA <- merge(pairsA,     flanagan[, .(ctrl_probe = probe, icc_ctrl = value)], by = "ctrl_probe")

dA <- rbind(data.table(set = "hvCpGs", icc = pairsA$icc_hv),
            data.table(set = "t0_distribution-matched controls", icc = pairsA$icc_ctrl),
            data.table(set = "array background",
                       icc = flanagan[probe %in% background, value]))
dA[, set := factor(set, levels = c("hvCpGs", "t0_distribution-matched controls", "array background"))]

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
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  scale_y_continuous(limits = c(-0.5, 1.15), breaks = seq(-0.5, 1, 0.5)) +
  labs(x = NULL, y = "Intra-class correlation coefficient\nin WBCs (Flanagan et al.)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

################################################################################
## 5. Figure S6B — overlap with age-variably methylated probes (Slieker et al.)
################################################################################
## Same hvCpG-control pairs as Fig S6A (matched in GSE61151 t0)
t0_background <- intersect(background, rownames(betas_t0))   # array background covered in GSE61151
setsB <- list("hvCpGs"                           = matched_t0$hv_probe,
              "t0_distribution-matched controls" = matched_t0$ctrl_probe,   # kept as pairs (may repeat, ASSUMPTION 1)
              "array background"                 = t0_background)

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
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  labs(x = NULL, y = "Proportion of CpGs overlapping\nage variably methylated probes\n(Slieker et al.)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

figS6 <- cowplot::plot_grid(pS6A, pS6B, nrow = 1, labels = c("A", "B"), align = "h", axis = "b")
ggsave(file.path(outdir, "FigS6_temporalStability_top1pc.pdf"), figS6, width = 9, height = 5.5, bg = "white")

################################################################################
## 6. Numbers for the text (same sentences as Maria's Results)
################################################################################
cat(sprintf(paste0(
  "\nThe temporal stability of hvCpGs was %s than that of controls (Wilcoxon paired ",
  "signed-rank test P = %.1e), with %.0f%% of hvCpGs considered temporally stable versus ",
  "%.0f%% of controls (n = %d pairs; array background: %.0f%%).\n",
  "%.1f%% of hvCpGs overlapped CpGs that show increased methylation variability with age, ",
  "compared to %.1f%% of t0 distribution-matched controls (n = %d pairs) and %.1f%% of the array background.\n"),
  ifelse(median(pairsA$icc_hv) > median(pairsA$icc_ctrl), "significantly greater", "lower"),
  wA$p.value, summA[set == "hvCpGs", pct_stable],
  summA[set == "t0_distribution-matched controls", pct_stable], nrow(pairsA),
  summA[set == "array background", pct_stable],
  100 * dB[set == "hvCpGs", prop], 100 * dB[set == "t0_distribution-matched controls", prop],
  nrow(matched_t0), 100 * dB[set == "array background", prop]))

## Legend (fill in n from the console):
# Figure SX. Methylation at hvCpGs is stable with age. A) The distribution of temporal
# ICC scores at N top 1% hvCpGs and CpGs with similar distribution of methylation Beta
# values at the first time-point (t0) covered in the Flanagan et al. (2015) dataset (see
# Methods). The horizontal line at ICC = 0.5 indicates the threshold specified by Flanagan
# et al. (2015) above which probes are considered to be temporally stable. *** indicates
# Wilcoxon paired signed-rank test p-value < 0.001. B) The proportion of the N top 1% hvCpGs and
# the same t0 distribution-matched controls as in A (Flanagan et al. dataset) that
# overlap probes showing increased variability with age in whole blood in a study of
# 18-to-88-year olds by Slieker et al. (2016). Error bars: bootstrapped 95% CI (1000 samples).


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
