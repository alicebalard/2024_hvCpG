################################################################################
## S08 — Association of OUR top 1% hvCpGs with reported EWAS trait associations
##       (replicates Derakhshan et al. 2022, NAR, Figure 4B / Supp Table S9)
##
## What Maria did (Methods, "EWAS trait associations at hvCpGs"):
##   - EWAS catalog (http://ewascatalog.org/): CpG-trait associations with
##     P < 1e-4 from published EWAS.
##   - Only traits for which >= 1% of hvCpGs overlap associated CpGs are kept.
##   - For each kept trait: enrichment odds ratio of hvCpGs relative to blood
##     distribution-matched controls, significance by Fisher's exact test.
##   - Fig 4B: odds ratios of the traits with FET P <= 0.01.
##
## What we do differently:
##   - hvCpGs = our top 1% hvCpGs (WGBS atlas) that are on the 450K array and
##     technically reliable, i.e. the subset tested in S07. The EWAS catalog is
##     (almost) entirely array-based, so only array CpGs can be tested.
##   - Controls = the GSE61151 t0 distribution-matched controls built in S07
##     (adult blood, 92 women; Maria used her 'Blood_Cauc' dataset, which cannot
##     be used here: her probe QC removed most of our hvCpGs, see S07 header).
##     Like Maria, each control is technically reliable and is never an hvCpG.
##     Controls can repeat in S07 (one control matched to several hvCpGs);
##     here each control CpG is counted ONCE (unique set), as in Maria's
##     Table 1 (3,566 controls for 4,108 matched hvCpGs).
##   - Only hvCpGs that received a control are used, so that hvCpGs and
##     controls cover the same CpGs' distributions (as in S07 Fig S6B).
##
## Inputs:
##   - S07 cache: gitignore/S07_KSmatched_GSE61151t0_reliable_<variant>.tsv
##     (run S07 with remove_unreliable <- TRUE first)
##   - EWAS catalog full download (http://www.ewascatalog.org/download/):
##     gitignore/EWAScatalog/ewascatalog-results.txt.gz  (one row per CpG-study result)
##     gitignore/EWAScatalog/ewascatalog-studies.txt.gz  (one row per study, with trait)
################################################################################

library(here)
library(data.table)
library(ggplot2)

variant  <- "SNP_SDASMrm"
p_ewas   <- 1e-4      # EWAS catalog significance threshold (paper)
min_prop <- 0.01      # keep traits overlapping >= 1% of hvCpGs (paper)
p_plot   <- 0.01      # Fig 4B shows traits with FET P <= 0.01 (paper)
autosomes_only <- TRUE   # TRUE = drop chrX/Y hvCpGs and controls, as Derakhshan et al. (whose
                         # QC removed sex chromosomes). On X, hypervariability mostly reflects
                         # the mixed-sex atlas (99 of 106 X/Y hvCpGs are sex-associated).
                         # Output files get the suffix "_autosomes" when TRUE.
tag <- if (autosomes_only) "_autosomes" else ""

outdir <- here("B_MultiTissues/dataOut/figures/script08")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

matched_file <- here(paste0("gitignore/S07_KSmatched_GSE61151t0_reliable_", variant, ".tsv"))  # made in S07 in pchuckle, copied in local 
ewas_dir     <- here("gitignore/EWAScatalog") ## DL from https://www.ewascatalog.org/download/
results_file <- file.path(ewas_dir, "ewascatalog-results.txt.gz")
studies_file <- file.path(ewas_dir, "ewascatalog-studies.txt.gz")
for (f in c(matched_file, results_file, studies_file))
  if (!file.exists(f)) stop("Missing input: ", f,
                            "\n(S07 cache: run S07; EWAS files: download from http://www.ewascatalog.org/download/)")

#### 1. hvCpGs and distribution-matched controls (from S07) ####################
matched <- fread(matched_file)                 # columns hv_probe, ctrl_probe, ks_p
hv   <- unique(matched$hv_probe)
ctrl <- unique(matched$ctrl_probe)             # each control counted once
stopifnot(!any(ctrl %in% hv))

## Sex-chromosome probes (450K annotation, hg19 chromosome names)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
ann    <- minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
sexchr <- rownames(ann)[ann$chr %in% c("chrX", "chrY")]
hv_all <- hv; ctrl_all <- ctrl                 # all chromosomes, kept for the sex check below
if (autosomes_only) { hv <- setdiff(hv, sexchr); ctrl <- setdiff(ctrl, sexchr) }
message(sprintf("hvCpGs: %s | unique distribution-matched controls: %s",
                format(length(hv), big.mark = ","), format(length(ctrl), big.mark = ",")))
# hvCpGs: 948 | unique distribution-matched controls: 780

#### 2. EWAS catalog: significant CpG-trait associations ########################
## Column names differ in case between catalog versions (CpG/cpg, P/p,
## StudyID/study_id, Trait/trait): lower-case them and accept both spellings.
pick <- function(dt, choices) { x <- intersect(choices, names(dt)); if (!length(x)) stop("none of: ", paste(choices, collapse = ", ")); x[1] }

res <- fread(results_file); setnames(res, tolower(names(res)))
stu <- fread(studies_file); setnames(stu, tolower(names(stu)))
res <- res[, .(cpg      = get(pick(res, c("cpg", "probe"))),
               p        = as.numeric(get(pick(res, c("p", "p.value", "pval")))),
               study_id = get(pick(res, c("study_id", "studyid"))))]
stu <- unique(stu[, .(study_id = get(pick(stu, c("study_id", "studyid"))),
                      trait    = tolower(trimws(get(pick(stu, c("trait"))))))])

## Significant results (P < 1e-4), joined to their study's trait
sig  <- merge(res[!is.na(p) & p < p_ewas], stu, by = "study_id")
ewas <- unique(sig[, .(cpg, trait)])           # one row per CpG-trait pair
message(sprintf("EWAS catalog: %s significant CpG-trait pairs, %s traits, %s CpGs",
                format(nrow(ewas), big.mark = ","), format(uniqueN(ewas$trait), big.mark = ","),
                format(uniqueN(ewas$cpg), big.mark = ",")))
# EWAS catalog: 6,296,275 significant CpG-trait pairs, 6,487 traits, 724,456 CpGs

## Overall: how many hvCpGs / controls have >= 1 association?
pct_any <- function(s) 100 * mean(s %in% ewas$cpg)
message(sprintf("CpGs with >= 1 EWAS association: hvCpGs %.1f%% (%s traits) | controls %.1f%%",
                pct_any(hv), uniqueN(ewas[cpg %in% hv, trait]), pct_any(ctrl)))
# CpGs with >= 1 EWAS association: hvCpGs 88.6% (344 traits) | controls 97.2%

#### 3. Per-trait enrichment of hvCpGs vs controls (Fisher's exact test) ########
tab <- ewas[, .(n_hv   = sum(cpg %in% hv),
                n_ctrl = sum(cpg %in% ctrl)), by = trait]
tab[, `:=`(prop_hv = 100 * n_hv / length(hv), prop_ctrl = 100 * n_ctrl / length(ctrl))]
tab <- tab[n_hv >= min_prop * length(hv)]      # traits overlapping >= 1% of hvCpGs

## 2x2 table per trait:            in trait     not in trait
##                     hvCpGs      n_hv         |hv| - n_hv
##                     controls    n_ctrl       |ctrl| - n_ctrl
fet <- function(a, c) {
  ft <- fisher.test(matrix(c(a, length(hv) - a, c, length(ctrl) - c), 2, byrow = TRUE))
  list(OR = unname(ft$estimate), OR_low = ft$conf.int[1], OR_high = ft$conf.int[2], p_FET = ft$p.value)
}
tab[, c("OR", "OR_low", "OR_high", "p_FET") := rbindlist(Map(fet, n_hv, n_ctrl))]
tab[, FDR := p.adjust(p_FET, "BH")]
setorder(tab, p_FET)

## Study IDs behind each kept trait (as in Supp Table S9 in Derakhshan et al.)
ids <- sig[trait %in% tab$trait & cpg %in% hv, .(EWAS_catalog_StudyIDs = paste(unique(study_id), collapse = "; ")), by = trait]
tab <- merge(tab, ids, by = "trait", all.x = TRUE)[order(p_FET)]

## Save
fwrite(tab, file.path(outdir, paste0("TableS_EWAStraits_top1pc", tag, ".tsv")), sep = "\t")

## order traits by odds ratio: most depleted at the top, most enriched at the bottom
tabfinal <- tab[, .(trait, n_hv, prop_hv = round(prop_hv, 2), n_ctrl, prop_ctrl = round(prop_ctrl, 2),
                    OR = round(OR, 2), p_FET = signif(p_FET, 2), FDR = signif(FDR, 2))]

tabfinal
fwrite(tabfinal, file.path(here("B_MultiTissues/dataOut/figures/final/supp/"), 
                           paste0("TableS_script08_EWAStraits_top1pc_clean", tag, ".tsv")), sep = "\t")

## Output with autosomes_only = FALSE (all chromosomes):
#                                          trait  n_hv prop_hv n_ctrl prop_ctrl    OR   p_FET     FDR
# 1:                             gestational age    19    1.80    161     20.20  0.07 1.3e-42 1.9e-41
# 2:                                      tissue   393   37.29    541     67.88  0.28 2.8e-39 1.9e-38
# 3:                                         age   684   64.90    660     82.81  0.38 3.8e-18 1.8e-17
# 4:                        fetal vs adult liver    16    1.52     77      9.66  0.14 8.2e-16 2.9e-15
# 5:                  clear cell renal carcinoma    36    3.42    100     12.55  0.25 1.2e-13 3.2e-13
# 6:                                         sex   229   21.73    231     28.98  0.68 4.1e-04 9.5e-04
# 7:                               hiv infection    33    3.13     46      5.77  0.53 7.2e-03 1.4e-02
# 8:                                   ethnicity    20    1.90      5      0.63  3.06 2.4e-02 4.1e-02
# 9:                  inflammatory bowel disease    65    6.17     31      3.89  1.62 3.4e-02 5.3e-02
# 10:                          ulcerative colitis    75    7.12     43      5.40  1.34 1.5e-01 2.1e-01
# 11:                                  infant sex    21    1.99     22      2.76  0.72 2.8e-01 3.6e-01
# 12:                             crohn's disease    71    6.74     45      5.65  1.21 3.8e-01 4.5e-01
# 13:                        monozygotic twinning    33    3.13     21      2.63  1.19 5.8e-01 6.2e-01
# 14: maternal education at the time of pregnancy    14    1.33     10      1.25  1.06 1.0e+00 1.0e+00

## Without sex chromosomes:
#                                          trait  n_hv prop_hv n_ctrl prop_ctrl    OR   p_FET     FDR
# 1:                                      tissue   315   33.23    538     68.97  0.22 2.7e-50 4.1e-49
# 2:                             gestational age    19    2.00    161     20.64  0.08 1.7e-39 1.3e-38
# 3:                        fetal vs adult liver    16    1.69     77      9.87  0.16 2.1e-14 1.0e-13
# 4:                  clear cell renal carcinoma    29    3.06     98     12.56  0.22 3.6e-14 1.4e-13
# 5:                                         sex   130   13.71    216     27.69  0.42 6.7e-13 2.0e-12
# 6:                                         age   684   72.15    660     84.62  0.47 4.1e-10 1.0e-09
# 7:                               hiv infection    26    2.74     44      5.64  0.47 3.0e-03 6.5e-03
# 8:                                   ethnicity    20    2.11      5      0.64  3.34 1.4e-02 2.6e-02
# 9:                  inflammatory bowel disease    63    6.65     31      3.97  1.72 1.9e-02 3.1e-02
# 10:                          ulcerative colitis    74    7.81     42      5.38  1.49 5.3e-02 8.0e-02
# 11:                             crohn's disease    70    7.38     45      5.77  1.30 2.1e-01 2.8e-01
# 12:                        monozygotic twinning    33    3.48     21      2.69  1.30 4.1e-01 5.1e-01
# 13:                                  infant sex    21    2.22     22      2.82  0.78 4.4e-01 5.1e-01
# 14:     crisp2 protein levels (seqid = 9282-12)    10    1.05      7      0.90  1.18 8.1e-01 8.4e-01
# 15: maternal education at the time of pregnancy    14    1.48     10      1.28  1.15 8.4e-01 8.4e-01

## Sex chromosomes: how many hvCpGs / controls, and does the sex depletion survive on autosomes?
## (uses all chromosomes whatever autosomes_only is)
message(sprintf("On chrX/Y: %d of %d hvCpGs, %d of %d controls",
                sum(hv_all %in% sexchr), length(hv_all), sum(ctrl_all %in% sexchr), length(ctrl_all)))
# On chrX/Y: 106 of 1054 hvCpGs, 17 of 797 controls
## --> X/Y probes are among the hvCpGs, not the controls. 106 of 1,054 hvCpGs (10%) are on X/Y, against 17 of 797 controls (2%).

hv_a <- setdiff(hv_all, sexchr); ctrl_a <- setdiff(ctrl_all, sexchr)     # autosomes only
for (tr in c("sex", "infant sex")) {
  s  <- ewas[trait == tr, cpg]
  a  <- sum(hv_a %in% s); c <- sum(ctrl_a %in% s)
  ft <- fisher.test(matrix(c(a, length(hv_a) - a, c, length(ctrl_a) - c), 2, byrow = TRUE))
  message(sprintf("%s, autosomes only: hvCpGs %.1f%% (%d/%d) vs controls %.1f%% (%d/%d), OR = %.2f, P = %.2g",
                  tr, 100 * a / length(hv_a), a, length(hv_a), 100 * c / length(ctrl_a), c, length(ctrl_a),
                  ft$estimate, ft$p.value))
}
# sex, autosomes only: hvCpGs 13.7% (130/948) vs controls 27.7% (216/780), OR = 0.42, P = 6.7e-13
# infant sex, autosomes only: hvCpGs 2.2% (21/948) vs controls 2.8% (22/780), OR = 0.78, P = 0.44

## See tab above results for sex:
#                                          trait  n_hv prop_hv n_ctrl prop_ctrl    OR   p_FET     FDR
# 6:                                         sex   229   21.73    231     28.98  0.68 4.1e-04 9.5e-04

# Almost all X/Y hvCpGs are sex-associated. Overall, 229 hvCpGs were sex-associated 
# and 130 remain on autosomes, so 99 of the 106 X/Y hvCpGs (93%) are sex-associated. 
# Their hypervariability most likely reflects the mix of male and female donors in the
# atlas (X-inactivation in women only), not interindividual variation

# On autosomes, the depletion is stronger. Without X/Y, 13.7% of hvCpGs vs 27.7% 
# of controls are sex-associated (OR 0.42, P = 6.7 × 10⁻¹³), compared with OR 0.68 
# with them. The X hvCpGs had been pulling the hvCpG proportion up.

# "Infant sex" is not significant either way (OR 0.78, P = 0.44)

#### 4. Figure (as Fig 4B): odds ratios of all traits overlapping >= 1% of hvCpGs
tab[, trait := factor(as.character(trait), levels = as.character(trait)[order(OR, decreasing = TRUE)])]
g <- ggplot(tab[tab$FDR < 0.05,], aes(x = OR, y = trait)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbar(aes(xmin = OR_low, xmax = OR_high), width = 0.2, orientation = "y") +
  geom_point(aes(fill = -log10(FDR)), shape = 21, size = 3) +
  scale_x_log10(breaks = c(0.05, 0.1, 0.25, 0.5, 1, 2, 4, 10)) +
  scale_fill_viridis_c(name = expression(-log[10](pFDR))) +
  labs(x = "Odds ratio, log scale (top 1% hvCpGs vs distribution-matched controls)\n< 1: depleted   |   > 1: enriched",
       y = NULL) +
  theme_bw(base_size = 11)
ggsave(file.path(outdir, paste0("Fig4B_EWAStraitEnrichment_top1pc", tag, ".pdf")), g,
       width = 7, height = 1.2 + 0.3 * nrow(tab))

## Save in supp folder
ggsave(here(paste0("B_MultiTissues/dataOut/figures/final/supp/FigS_scriptS08_EWAStraitEnrichment_top1pc", tag, ".pdf")), g,
       width = 7, height = 1.2 + 0.3 * nrow(tab))

#### 5. Results sentences ######################################################
message(sprintf(paste0(
  "%.0f%% of the %s top 1%% hvCpGs on the 450K array%s show significant associations ",
  "(P < 1e-4) with one or more of %s traits in the EWAS catalog (%.0f%% of distribution-matched controls). ",
  "Of the %s traits overlapping >= 1%% of hvCpGs, %s differ from distribution-matched controls ",
  "at FDR < 0.05: %s depleted and %s enriched."),
  pct_any(hv), format(length(hv), big.mark = ","), if (autosomes_only) " (autosomes)" else "",
  uniqueN(ewas[cpg %in% hv, trait]), pct_any(ctrl),
  nrow(tab), tab[FDR < 0.05, .N], tab[FDR < 0.05 & OR < 1, .N], tab[FDR < 0.05 & OR > 1, .N]))

# 90% of the 1,054 top 1% hvCpGs on the 450K array show significant associations 
# (P < 1e-4) with one or more of 348 traits in the EWAS catalog 
# (97% of distribution-matched controls). Of the 14 traits overlapping >= 1% of hvCpGs,
#   8 differ from distribution-matched controls at FDR < 0.05: 7 depleted and 1 enriched.

# 89% of the 948 top 1% hvCpGs on the 450K array (autosomes) show significant associations 
# (P < 1e-4) with one or more of 344 traits in the EWAS catalog (97% of distribution-matched controls).
# Of the 15 traits overlapping >= 1% of hvCpGs, 9 differ from distribution-matched controls at FDR < 0.05: 
#   7 depleted and 2 enriched.
