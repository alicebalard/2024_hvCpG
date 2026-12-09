###################################################
## Plot cell type variability for high hv scores ##
###################################################

#####################################################################
## Prepare
library(here)
## Load libraries
source(here("B_MultiTissues", "quiet_library.R"))
library(data.table)
library(ggplot2)

## Load functions
if (!exists("functionsLoaded")) {
  source(here("B_MultiTissues/03_exploreResults", "functions.R"))}

## Final table of results
table3layers_coveredIn3dt <- readRDS(here("gitignore/table3layers_coveredIn3dt.RDS"))
#####################################################################

length(table3layers_coveredIn3dt$chr_pos) # 20249285

## On pchuckle, calculate SD for all 20249285 CpGs accross their 3 samples or more,
## and its percentile within each cell type -- all done in python (S01)

## Write the list of all CpGs (one chr_pos per line, no header)
fwrite(list(table3layers_coveredIn3dt$chr_pos),
       here("gitignore/CpG_all_coveredIn3.txt"), col.names = FALSE)
## --> Send to pchuckle gitignore

#########################
## Candidates to check ##
#########################

## A. Select hv positions with top 1%, top 5%, top 10% scores
top1pcCpGs <- table3layers_coveredIn3dt$chr_pos[table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers >= 99]
top5pcCpGs <- table3layers_coveredIn3dt$chr_pos[table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers >= 95]
top10pcCpGs <- table3layers_coveredIn3dt$chr_pos[table3layers_coveredIn3dt$percentile_logBF_per_ds_allLayers >= 90]

rm(table3layers_coveredIn3dt)

## B. Load germ layer specific hypervariable sites from script 05
germLayerCandidates <- readRDS(here("B_MultiTissues/dataOut/germLayerCandidates.RDS"))
table(germLayerCandidates$category) 
# control_3layers    control_none       ecto_only       endo_only        endoecto 
# 1000            1000             297              18              18 
# endomeso       meso_only        mesoecto 
# 39              63               3 
## control_none: 1000 random CpGs from each non-layer-specific class (in bottom 50%)
## control_3layers: hv (in top 1%) in all 3 layers

## Run on pchuckle. S01 does:
##  - coverage < 10 -> NA
##  - every beta file is one sample (samples from the same person NOT merged)
##  - SD only if >= 3 samples have a value, otherwise NA
##  - drops cell types with < 3 samples (they would be all NA)
##  - SD -> percentile within each cell type, against ALL CpGs
##   (same as ecdf(x)(x) * 100; NA stays NA), rounded DOWN to a whole
##   number (0-100), so "pct >= 99" is exactly "SD in the top 1%"

# source /share/apps/source_files/python/python-3.13.0a6.source
# cd /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/03_exploreResults
# python3 computeSDperCellType.py \
#   --cpg_list /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/CpG_all_coveredIn3.txt \
#   --cpg_bed /SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/wgbs_tools/references/hg38/CpG.bed.gz \
#   --beta_files "/SAN/ghlab/epigen/Alice/hvCpG_project/data/WGBS_human/AtlasLoyfer/betaFiles/GSM*.hg38.beta" \
#   --meta /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/B_MultiTissues/01_dataPrep/SupTab1_Loyfer2023_amended.csv \
#   --output /SAN/ghlab/epigen/Alice/hvCpG_project/code/2024_hvCpG/gitignore/pctSD_perCellType_allCpGs.tsv \
#   --minCov 10 --minSamples 3

## 3. Load the SD percentiles: one row per CpG (all ~20M), one column per cell type.
##    Values are whole numbers, so they load as integers (~3.7 GB for 20M x 46).
pctSD <- fread(here("gitignore/pctSD_perCellType_allCpGs.tsv"))
cellTypes <- setdiff(names(pctSD), "chr_pos")
length(cellTypes) # cell types with >= 3 samples (expect 46)

## Index the table by CpG, so any set of targets can be pulled out quickly
setkey(pctSD, chr_pos)

## Small helper function that pulls out the rows of pctSD for a given list of CpGs, 
## quickly and without copying the whole table, as a data.table (J() is short for data.table())
getTargets <- function(cpgs) pctSD[J(cpgs), nomatch = NULL]

################################################################################
## Histogram with 3 colours (top 1, 5, 10% hvCpGs):
## x = SD percentile (in bins), y = average number of cell types (out of 46)
## in which the CpGs have their SD in that bin

binWidth <- 10  # percentile bin size (e.g. 5 or 10)

## For a set of CpGs, count (CpG x cell type) pairs in each SD percentile bin,
## then divide by the number of CpGs -> average number of cell types per CpG.
## Column by column with tabulate(), so the table is never reshaped/copied in full.
## Percentile 100 (the maximum) goes into the last bin.
nBins <- 100 / binWidth
countPerBin <- function(cpgs) {
  m <- getTargets(cpgs)
  counts <- Reduce(`+`, lapply(cellTypes, function(ct) {
    binIndex <- pmin(m[[ct]] %/% binWidth, nBins - 1L) + 1L  # 0-9 -> 1, ..., 90-100 -> 10
    tabulate(binIndex, nbins = nBins)                          # NA are ignored
  }))
  data.table(bin = (seq_len(nBins) - 1) * binWidth, nCellTypes = counts / nrow(m))
}

pctBinDT <- rbind(
  data.table(group = "Top 1%",  countPerBin(top1pcCpGs)),
  data.table(group = "Top 5%",  countPerBin(top5pcCpGs)),
  data.table(group = "Top 10%", countPerBin(top10pcCpGs)))
pctBinDT[, group := factor(group, levels = c("Top 1%", "Top 5%", "Top 10%"))]

## Expected for random CpGs: their SD percentiles are spread evenly, so each bin
## gets (average number of cell types with an SD per CpG) / number of bins.
## pctSD[[ct]] reads one column without copying the table.
nWithSD <- sum(sapply(cellTypes, function(ct) sum(!is.na(pctSD[[ct]])))) / nrow(pctSD)
expectedRandomBin <- nWithSD / nBins

## Plot
plot <- ggplot(pctBinDT, aes(x = bin + binWidth / 2, y = nCellTypes, fill = group)) +
  geom_col(position = "dodge", width = binWidth * 0.9) +
  geom_hline(yintercept = expectedRandomBin, linetype = "dashed", colour = "grey40") +
  scale_x_continuous(breaks = seq(0, 100, by = binWidth)) +
  scale_fill_brewer(palette = "Pastel1") +
  labs(x = "SD percentile (within cell type)",
       y = "Average number of cell types per CpG in which\nthe top hvCpG fall in a given SD percentile",
       fill = "hvCpG score") +
  theme_minimal() +
  theme(legend.position = "inside", 
        legend.position.inside = c(0.02, 0.98),  # x, y as fractions of the panel
        legend.justification = c(0, 1),           # anchor the legend by its top-left corner
        legend.background = element_rect(fill = "white", colour = NA))
plot

ggplot2::ggsave(
  filename = here::here(paste0("B_MultiTissues/dataOut/figures/script06/SDaccrossTissues.pdf")),
  plot = plot, width = 5, height = 5)

################################################################################
## Numbers for the Fig. 2 results text

## Per group: average number of cell types with an SD estimate per CpG
## (= sum over all bins; ~46)
totDT <- pctBinDT[, .(nTotal = sum(nCellTypes)), by = group]

## Per group: average number of cell types in the top SD bin (90-100)
topDT <- pctBinDT[bin == 100 - binWidth, .(group, nTop = nCellTypes)]
topDT <- merge(topDT, totDT, by = "group")
topDT[, pctTop := 100 * nTop / nTotal]        # % of cell types in the top bin
topDT[, foldVsChance := pctTop / binWidth]    # chance = binWidth % (10%)

## Per group: highest bin value below the 60th percentile
lowDT <- pctBinDT[bin < 60, .(maxLow = max(nCellTypes)), by = group]

topDT
lowDT
expectedRandomBin

## Fill in the text
g <- function(dt, grp, col) dt[group == grp][[col]]
cat(sprintf(paste0(
  "For top 1%% hvCpGs, the SD was in the top %d%% of its cell type in an average of ",
  "%.1f of %d cell types (%.0f%%), about %.0f times more than the %d%% expected by chance. ",
  "This enrichment weakened as the threshold was relaxed: %.1f cell types (%.0f%%) for the ",
  "top 5%% and %.1f cell types (%.0f%%) for the top 10%%. Few hvCpGs fell in the lower SD ",
  "percentiles. Each bin below the 60th percentile contained at most %.1f cell types per CpG, ",
  "below the %.1f expected by chance.\n"),
  binWidth,
  g(topDT, "Top 1%", "nTop"), length(cellTypes), g(topDT, "Top 1%", "pctTop"),
  g(topDT, "Top 1%", "foldVsChance"), binWidth,
  g(topDT, "Top 5%", "nTop"),  g(topDT, "Top 5%", "pctTop"),
  g(topDT, "Top 10%", "nTop"), g(topDT, "Top 10%", "pctTop"),
  max(lowDT$maxLow), expectedRandomBin))

#################################################
## Same plot, but for the germlayer candidates ##
#################################################

## One block per category, using the same countPerBin() as for Fig. 2
categories <- c("control_none", "ecto_only", "endo_only", "meso_only",
                "endoecto", "endomeso", "mesoecto", "control_3layers")

## Display names for the categories (edit the right-hand side as you like)
catLabels <- c(
  control_none    = "Not hypervariable anywhere",
  ecto_only       = "Ectoderm hv only",
  endo_only       = "Endoderm hv only",
  meso_only       = "Mesoderm hv only",
  endoecto        = "Endoderm + ectoderm hv",
  endomeso        = "Endoderm + mesoderm hv",
  mesoecto        = "Mesoderm + ectoderm hv",
  control_3layers = "All 3 germ layers hv")

glBinDT <- rbindlist(lapply(categories, function(cat) {
  cpgs <- germLayerCandidates[category == cat, cpg_site]
  nFound <- nrow(getTargets(cpgs))   # CpGs present in pctSD
  data.table(group = sprintf("%s\n(n = %d)", catLabels[[cat]], nFound), countPerBin(cpgs))
}))
glBinDT[, group := factor(group, levels = unique(group))]  # keep the order of `categories`

## Plot: one panel per category (8 groups side by side would be too crowded)
plotGL <- ggplot(glBinDT, aes(x = bin + binWidth / 2, y = nCellTypes, fill = group)) +
  geom_col(width = binWidth * 0.9) +
  geom_hline(yintercept = expectedRandomBin, linetype = "dashed", colour = "grey40") +
  facet_wrap(~ group, ncol = 4) +
  scale_x_continuous(breaks = seq(0, 100, by = 20)) +
  scale_fill_brewer(palette = "Pastel1") +
  labs(x = "SD percentile (within cell type)",
       y = "Average number of cell types per CpG in which\nthe CpGs fall in a given SD percentile") +
  theme_minimal() +
  theme(legend.position = "none")   # the panel titles already name the groups
plotGL

ggplot2::ggsave(
  filename = here::here("B_MultiTissues/dataOut/figures/script06/SDaccrossTissues_germLayerCandidates.pdf"),
  plot = plotGL, width = 10, height = 5)
