################################################################################
## S07 — Replicate Derakhshan et al. 2022 (NAR) Supplementary Figure S6
##       with OUR top 1% hvCpGs (202,493 CpGs, atlas-wide score) instead of
##       Maria's 4,143 hvCpGs.
##
## What Maria did (copied from the paper; used as the spec for this script):
##
##  hvCpG set (Table 1 + Results): hvCpGs "reported as technically reliable";
##     187 technically unreliable probes were removed.
##
##  Probe reliability (Methods): a probe is technically UNRELIABLE if
##     ICC <= 0.4  in Sugden et al. 2020 (450K vs EPIC, 365 blood samples), OR
##     ICC <= 0.37 in Bose et al. 2014 (technical replicates, 265 ARIC samples).
##
##  Distribution-matched controls (Methods): for each hvCpG, a two-sided
##     Kolmogorov-Smirnov test (ks.test) compares its methylation Beta values
##     with those of EVERY technically reliable background CpG; the background
##     CpG with the GREATEST p-value is chosen, and it must have p > 0.1
##     (otherwise that hvCpG has no control and is dropped).
##     - Fig S6A ('t0 distribution-matched controls'): matching done in the
##       Flanagan et al. data at the FIRST time point (GEO GSE61151).
##     - Fig S6B ('distribution-matched controls'): matching done in the
##       'Blood_Cauc' dataset (Maria's processed dataset).
##
##  Fig S6A: violins of the per-probe temporal ICC (Flanagan et al. 2015; WBC
##     samples ~6 years apart, 92 women) for hvCpGs, t0 distribution-matched
##     controls and array background. Dashed line at ICC = 0.5 (Flanagan's
##     "temporally stable" threshold). *** = Wilcoxon PAIRED signed-rank test
##     (hvCpG vs its own control) p < 0.001. Text reports % with ICC >= 0.5.
##
##  Fig S6B: proportion of hvCpGs, distribution-matched controls and array
##     background overlapping probes with increasing variability with age in
##     whole blood (age-variably methylated probes, Slieker et al. 2016, 18-88
##     yrs). Error bars = bootstrapped 95% CI ("All bootstrapped 95% confidence
##     intervals were calculated over 1000 bootstrap samples").
##
## EXTRA (not in Maria's figure, asked for "technical reps are okay"):
##  Fig S6C: Bose et al. technical-replicate ICC (and Sugden 450K-vs-EPIC ICC)
##     for the top 1% probes BEFORE the reliability filter, vs array background.
##     NB: this must be done BEFORE filtering, otherwise it is circular (the
##     filter itself uses these ICCs, and all controls are reliable by design).
##
## Points where the paper is not explicit, and what this script does
## (marked "## ASSUMPTION" in the code):
##  (1) Controls are picked independently for each hvCpG, so one background
##      CpG can be the control of several hvCpGs (the paper describes a
##      per-hvCpG choice with no mention of removing used controls).
##  (2) Candidate controls = technically reliable array-background CpGs; the
##      paper's background includes hvCpGs. Flag `exclude_hv_from_candidates`
##      (default FALSE = literal reading).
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
ncores  <- 8           # cores for the KS matching
K_cand  <- 50          # see section 3: number of smallest-D candidates re-tested with ks.test
exclude_hv_from_candidates <- FALSE   ## ASSUMPTION (2)

outdir <- here("B_MultiTissues/dataOut/figures/script07")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## Probe <-> hg38 dictionary: dico$CpG (cg probe ID), dico$chrpos_hg38
source(here("B_MultiTissues/03_exploreResults/makeProbes2GenDictionary.R"))
#####################################################################

################################################################################
## 0. INPUT FILES  ---- EDIT PATHS / COLUMN NAMES HERE ----
################################################################################
## (a) Our hvCpGs: the exact top 1% (202,493 hg38 positions, written in S05)
top1pc_file <- here("B_MultiTissues/dataOut/CpG2extractS05_top1pc.txt")

## (b) All CpGs scored in our atlas analysis (20,249,285 hg38 positions, column
##     chr_pos, same format as dico$chrpos_hg38) -> defines our "array background".
##     Same table S05 uses to write the top 1% file.
allCpGs_file <- here("gitignore/table3layers_coveredIn3dt.RDS")

## (c) Per-probe published tables (probe IDs = 450K cg IDs).
ref <- list(
  ## Flanagan et al. 2015 (Cancer Epidemiol Biomarkers Prev 24:221) supp. table: temporal ICC
  flanagan = list(file = here("B_MultiTissues/dataIn/Flanagan2015_ICC.csv"),
                  probe_col = "probe", value_col = "ICC"),
  ## Slieker et al. 2016 (Genome Biol) supp. table: age-variably methylated probes
  slieker  = list(file = here("B_MultiTissues/dataIn/Slieker2016_aVMPs.csv"),
                  probe_col = "probe"),
  ## Sugden et al. 2020 (Patterns) supp. table: 450K vs EPIC ICC
  sugden   = list(file = here("B_MultiTissues/dataIn/Sugden2020_ICC.csv"),
                  probe_col = "probe", value_col = "ICC"),
  ## Bose et al. 2014 (BMC Bioinformatics 15:312) supp. table: technical-replicate ICC
  bose     = list(file = here("B_MultiTissues/dataIn/Bose2014_ICC.csv"),
                  probe_col = "probe", value_col = "ICC"))

## (d) Methylation data used for the KS matching (matrix: rows = 450K probe IDs,
##     columns = samples, Beta values)
##  - GSE61151 (Flanagan) is downloaded below with GEOquery; set how the FIRST
##    time point is identified in the GEO sample annotation (run section 2 once,
##    look at the printed table, then edit these two lines)
gse61151_t0_column <- "characteristics_ch1.1"   # EDIT: pData column holding the time point
gse61151_t0_value  <- "time point: 1"           # EDIT: its value for the first sample
##  - Maria's processed 'Blood_Cauc' Beta matrix (ask Maria for the exact object
##    she matched on)
bloodCauc_file <- here("B_MultiTissues/dataIn/Blood_Cauc_betas.RDS")   # EDIT

################################################################################
## 1. hvCpG set, array background, technical reliability
################################################################################
read_ref <- function(r) {
  x <- if (grepl("\\.xlsx?$", r$file)) as.data.table(readxl::read_excel(r$file)) else fread(r$file)
  cols <- c(r$probe_col, r$value_col)
  stopifnot(all(cols %in% names(x)))            # wrong column names -> edit section 0
  x <- x[, ..cols]
  setnames(x, c("probe", if (!is.null(r$value_col)) "value"))
  unique(x, by = "probe")
}
flanagan <- read_ref(ref$flanagan)
slieker  <- read_ref(ref$slieker)
sugden   <- read_ref(ref$sugden)
bose     <- read_ref(ref$bose)

## Our top 1% (hg38) -> 450K probe IDs
top1pc <- fread(top1pc_file, header = FALSE)[[1]]
stopifnot(length(unique(top1pc)) == 202493)
## dico also holds EPIC-only probes: keep 450K probes only (all reference data are 450K)
dico450 <- dico[dico$array %in% c("450k", "450k and EPIC"), ]
to_probe <- function(chrpos) unique(na.omit(dico450$CpG[match(chrpos, dico450$chrpos_hg38)]))
hv_all_probes <- to_probe(top1pc)

## Array background (ASSUMPTION 3): 450K probes scored in our atlas
allCpGs    <- readRDS(allCpGs_file)$chr_pos
background <- to_probe(allCpGs); rm(allCpGs)
stopifnot(all(hv_all_probes %in% background))
## Check of the probe -> hg38 mapping: if only ~half of the 450K probes are found
## among our scored CpGs, suspect a strand offset (probe C on - strand = pos + 1)
message(sprintf("%.1f%% of 450K probes are among our scored CpGs",
                100 * length(background) / length(unique(dico450$CpG))))

## Technically unreliable = ICC <= 0.4 (Sugden) OR ICC <= 0.37 (Bose)
unreliable <- union(sugden[value <= 0.4,  probe],
                    bose  [value <= 0.37, probe])

## Maria's hvCpG definition requires technical reliability -> same here
hv_probes <- setdiff(hv_all_probes, unreliable)
reliable_background <- setdiff(background, unreliable)

cat(sprintf(paste0(
  "Top 1%% hvCpGs: %s; on the 450K array: %s; technically unreliable removed: %s;\n",
  "final hvCpG probes: %s. Array background: %s probes (%s technically reliable).\n"),
  format(length(top1pc), big.mark = ","), format(length(hv_all_probes), big.mark = ","),
  format(length(hv_all_probes) - length(hv_probes), big.mark = ","),
  format(length(hv_probes), big.mark = ","), format(length(background), big.mark = ","),
  format(length(reliable_background), big.mark = ",")))

## Candidate controls for the KS matching
candidates <- if (exclude_hv_from_candidates) setdiff(reliable_background, hv_all_probes) else reliable_background

################################################################################
## 2. Methylation matrices for the matching
################################################################################
## 2a. GSE61151, first time point (t0)
f_t0 <- here("gitignore/GSE61151_t0_betas.RDS")
if (!file.exists(f_t0)) {
  library(GEOquery)
  gse <- getGEO("GSE61151", GSEMatrix = TRUE)[[1]]
  pd  <- pData(gse)
  ## Look at the annotation to find the time-point column, then edit section 0
  print(lapply(pd[, grepl("characteristics|title|source", names(pd))], function(z) head(table(z), 10)))
  stopifnot(gse61151_t0_column %in% names(pd))
  t0_samples <- rownames(pd)[pd[[gse61151_t0_column]] == gse61151_t0_value]
  message("t0 samples: ", length(t0_samples))      # expect 92 (one per woman)
  betas <- exprs(gse)
  ## If the series matrix holds no Betas, download the processed supplementary
  ## file from GEO instead and read it here
  stopifnot(nrow(betas) > 400000)
  saveRDS(betas[, t0_samples], f_t0)
}
betas_t0 <- readRDS(f_t0)

## 2b. Blood_Cauc (Maria's dataset)
betas_bc <- readRDS(bloodCauc_file)

################################################################################
## 3. Distribution matching by Kolmogorov-Smirnov, exactly as in the paper:
##    for each hvCpG, ks.test against every technically reliable background
##    CpG, keep the one with the greatest p-value, require p > 0.1.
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
}')

## Flatten a Beta matrix into sorted, NA-free vectors (one per probe)
flatten <- function(M) {
  l   <- lapply(seq_len(nrow(M)), function(i) sort(M[i, ]))   # sort() drops NAs
  len <- lengths(l)
  list(v = unlist(l, use.names = FALSE), len = len,
       start = c(0L, cumsum(len)[-length(len)]), raw = l)
}

ks_match <- function(betas, hv, cand, tag) {
  f_out <- file.path(here("gitignore"), paste0("S07_KSmatched_", tag, "_", variant, ".tsv"))
  if (file.exists(f_out)) return(fread(f_out))
  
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
  message(sprintf("[%s] %d of %d hvCpGs matched (KS p > 0.1)", tag, nrow(res), sum(keepQ)))
  fwrite(res, f_out, sep = "\t")
  res
}

matched_t0 <- ks_match(betas_t0, hv_probes, candidates, "GSE61151t0")   # for Fig S6A
matched_bc <- ks_match(betas_bc, hv_probes, candidates, "BloodCauc")    # for Fig S6B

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
              "distribution-matched controls" = "grey75",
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
summA  <- dA[, .(n = .N, median_ICC = median(icc), pct_stable = 100 * mean(icc >= 0.5)), by = set]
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
bc_background <- intersect(background, rownames(betas_bc))   # array background covered in Blood_Cauc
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
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  labs(x = NULL, y = "Proportion of CpGs overlapping\nage variably methylated probes\n(Slieker et al.)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

figS6 <- cowplot::plot_grid(pS6A, pS6B, nrow = 1, labels = c("A", "B"), align = "h", axis = "b")
ggsave(file.path(outdir, "FigS6_temporalStability_top1pc.pdf"), figS6, width = 9, height = 5.5, bg = "white")

################################################################################
## 6. EXTRA Figure — technical replicates (not in Maria's Fig S6)
##    Top 1% probes BEFORE the reliability filter vs array background.
##    Dashed lines = the thresholds used to call a probe unreliable.
################################################################################
tech_plot <- function(tab, thr, ylab) {
  d <- rbind(data.table(set = "hvCpGs",           icc = tab[probe %in% hv_all_probes, value]),
             data.table(set = "array background", icc = tab[probe %in% background,    value]))
  d[, set := factor(set, levels = c("hvCpGs", "array background"))]
  w <- wilcox.test(icc ~ set, data = d)
  print(d[, .(n = .N, median_ICC = median(icc), pct_unreliable = 100 * mean(icc <= thr)), by = set]); print(w)
  ggplot(d, aes(set, icc, fill = set)) +
    geom_violin(colour = NA, scale = "width") +
    geom_hline(yintercept = thr, linetype = 2) +
    scale_fill_manual(values = set_cols) +
    labs(x = NULL, y = ylab) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}
pT1 <- tech_plot(bose,   0.37, "ICC between technical replicates\n(Bose et al.)")
pT2 <- tech_plot(sugden, 0.4,  "ICC between 450K and EPIC\n(Sugden et al.)")
ggsave(file.path(outdir, "FigSX_technicalReliability_top1pc.pdf"),
       cowplot::plot_grid(pT1, pT2, nrow = 1, labels = c("A", "B")),
       width = 7, height = 5.5, bg = "white")

################################################################################
## 7. Numbers for the text (same sentences as Maria's Results)
################################################################################
cat(sprintf(paste0(
  "\nThe temporal stability of hvCpGs was %s than that of controls (Wilcoxon paired ",
  "signed-rank test P = %.1e), with %.0f%% of hvCpGs considered temporally stable versus ",
  "%.0f%% of controls (n = %d pairs; array background: %.0f%%).\n",
  "%.1f%% of hvCpGs overlapped CpGs that show increased methylation variability with age, ",
  "compared to %.1f%% of blood distribution-matched controls (n = %d pairs) and %.1f%% of the array background.\n"),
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
# Wilcoxon paired signed-rank test p-value < 0.001. B) The proportion of N top 1% hvCpGs and
# corresponding 'distribution-matched controls' covered in the 'Blood_Cauc' dataset that
# overlap probes showing increased variability with age in whole blood in a study of
# 18-to-88-year olds by Slieker et al. (2016). Error bars: bootstrapped 95% CI (1000 samples).