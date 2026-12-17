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
##   - Controls = distribution-matched controls built in S07 in Maria's
##     'Blood_Cauc' dataset (as Maria; ctrl_dataset = "BloodCauc"). The GSE61151
##     t0 controls (raw Betas, 92 women) can be used instead as a sensitivity
##     analysis (ctrl_dataset = "GSE61151t0"). Like Maria, each control is
##     technically reliable and is never an hvCpG.
##     Controls can repeat in S07 (one control matched to several hvCpGs);
##     here each control CpG is counted ONCE (unique set), as in Maria's
##     Table 1 (3,566 controls for 4,108 matched hvCpGs).
##   - Only hvCpGs that received a control are used, so that hvCpGs and
##     controls cover the same CpGs' distributions (as in S07 Fig S6B).
##
## Inputs:
##   - S07 cache: gitignore/S07_KSmatched_<ctrl_dataset>_reliable_<variant>.tsv
##     (run S07 with remove_unreliable <- TRUE first)
##   - EWAS catalog full download (http://www.ewascatalog.org/download/):
##     gitignore/EWAScatalog/ewascatalog-results.txt.gz  (one row per CpG-study result)
##     gitignore/EWAScatalog/ewascatalog-studies.txt.gz  (one row per study, with trait)
################################################################################

library(here)
library(data.table)
library(ggplot2)

variant  <- "SNP_SDASMrm"
ctrl_dataset <- "BloodCauc"   # "BloodCauc" (as Maria) or "GSE61151t0" (sensitivity analysis)
p_ewas   <- 1e-4      # EWAS catalog significance threshold (paper)
min_prop <- 0.01      # keep traits overlapping >= 1% of hvCpGs (paper)
p_plot   <- 0.01      # Fig 4B shows traits with FET P <= 0.01 (paper)

outdir <- here("B_MultiTissues/dataOut/figures/script08")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

matched_file <- here(paste0("gitignore/S07_KSmatched_", ctrl_dataset, "_reliable_", variant, ".tsv"))
ewas_dir     <- here("gitignore/EWAScatalog")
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
message(sprintf("hvCpGs: %s | unique distribution-matched controls: %s",
                format(length(hv), big.mark = ","), format(length(ctrl), big.mark = ",")))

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

## Overall: how many hvCpGs / controls have >= 1 association?
pct_any <- function(s) 100 * mean(s %in% ewas$cpg)
message(sprintf("CpGs with >= 1 EWAS association: hvCpGs %.1f%% (%s traits) | controls %.1f%%",
                pct_any(hv), uniqueN(ewas[cpg %in% hv, trait]), pct_any(ctrl)))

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

## Study IDs behind each kept trait (as in Supp Table S9)
ids <- sig[trait %in% tab$trait & cpg %in% hv, .(EWAS_catalog_StudyIDs = paste(unique(study_id), collapse = "; ")), by = trait]
tab <- merge(tab, ids, by = "trait", all.x = TRUE)[order(p_FET)]
fwrite(tab, file.path(outdir, paste0("TableS9_EWAStraits_top1pc_", ctrl_dataset, ".tsv")), sep = "\t")
print(tab[, .(trait, n_hv, prop_hv = round(prop_hv, 2), n_ctrl, prop_ctrl = round(prop_ctrl, 2),
              OR = round(OR, 2), p_FET = signif(p_FET, 2), FDR = signif(FDR, 2))], nrows = 100)

#### 4. Figure (as Fig 4B): odds ratios of traits with FET P <= 0.01 ##########
pl <- tab[p_FET <= p_plot]
if (!nrow(pl)) { message("No trait with FET P <= ", p_plot, ": plotting the 10 smallest P instead"); pl <- head(tab, 10) }
pl[, trait := factor(trait, levels = rev(trait))]
g <- ggplot(pl, aes(x = OR, y = trait, fill = -log10(p_FET))) +
  geom_col() +
  geom_errorbar(aes(xmin = OR_low, xmax = OR_high), width = 0.2, orientation = "y") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_fill_viridis_c(name = expression(-log[10](FET~P))) +
  labs(x = "Enrichment odds ratio (hvCpGs vs distribution-matched controls)", y = NULL) +
  theme_bw(base_size = 11)
ggsave(file.path(outdir, paste0("Fig4B_EWAStraitEnrichment_top1pc_", ctrl_dataset, ".pdf")), g,
       width = 7, height = 1.2 + 0.3 * nrow(pl))

#### 5. Results sentences ######################################################
message(sprintf(paste0(
  "%.0f%% of the %s top 1%% hvCpGs on the 450K array show significant associations ",
  "(P < 1e-4) with one or more of %s traits in the EWAS catalog (%.0f%% of distribution-matched controls). ",
  "%s traits overlap >= 1%% of hvCpGs; %s are enriched (OR > 1, FET P <= %s) and %s depleted ",
  "relative to distribution-matched controls (%s with FDR < 0.05)."),
  pct_any(hv), format(length(hv), big.mark = ","), uniqueN(ewas[cpg %in% hv, trait]), pct_any(ctrl),
  nrow(tab), tab[OR > 1 & p_FET <= p_plot, .N], p_plot, tab[OR < 1 & p_FET <= p_plot, .N], tab[FDR < 0.05, .N]))
